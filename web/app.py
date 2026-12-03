#!/usr/bin/env python3
"""FastAPI WebSocket app for the indexed-query comparison demo."""
import asyncio
import os
import subprocess
import threading
from contextlib import asynccontextmanager
from pathlib import Path

from fastapi import FastAPI, HTTPException, WebSocket, WebSocketDisconnect
from fastapi.responses import FileResponse, JSONResponse

from web.query import (
    AF_LIMITS,
    CONSEQUENCES,
    SIGNIFICANCE,
    QueryError,
    engine_fields,
    parse_question,
    phrase_summary,
    phrase_with_ollama,
    summarize_rows,
    validate_query,
)

ROOT = Path(__file__).resolve().parents[1]
PAGE = Path(__file__).with_name("index.html")
WORKER_PATH = Path(os.environ.get("QUERY_WORKER", ROOT / "build" / "query_worker"))
VCF_PATH = Path(os.environ.get("VCF_PATH", ROOT / "data" / "demo.vcf"))
FIGURES_PATH = ROOT / "results" / "figures"
THREADS = max(1, int(os.environ.get("WEB_THREADS", "2")))
DESIGN_P = max(THREADS, int(os.environ.get("DESIGN_P", str(THREADS))))
PARTITION_FACTOR = max(1, int(os.environ.get("PARTITION_FACTOR", "4")))
MAX_BODY_CHARS = 2048
BENCHMARK_FIGURES = {
    "1_latency_by_query.png",
    "2_overall_ranking.png",
    "3_skew_load_balance.png",
    "4_modelled_scaling.png",
    "5_throughput.png",
}
METHOD_LABELS = {
    "full_scan": "Full scan",
    "bptree": "B+Tree (gene,pos)",
    "clustered_bptree": "Clustered B+Tree (gene,pos)",
    "lsm": "LSM-Tree (gene,pos)",
    "bitmap": "Multi-index + bitmap AND",
    "hash": "Parallel hash-partition",
    "proposed": "Proposed skew-aware index",
}


class CxxEngine:
    def __init__(self):
        if not WORKER_PATH.is_file():
            raise RuntimeError(f"Query worker executable not found: {WORKER_PATH}")
        if not VCF_PATH.is_file():
            raise RuntimeError(f"Demo VCF not found: {VCF_PATH}")
        command = [
            str(WORKER_PATH), "--serve", "--vcf", str(VCF_PATH),
            "--threads", str(THREADS), "--design-p", str(DESIGN_P),
            "--k", str(PARTITION_FACTOR), "--par-threshold", "0",
        ]
        self.process = subprocess.Popen(
            command, cwd=ROOT, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            text=True, encoding="utf-8", bufsize=1,
        )
        self.lock = threading.Lock()
        line = self.process.stdout.readline().rstrip("\r\n")
        if not line.startswith("READY\t"):
            self.process.terminate()
            raise RuntimeError(f"Query worker failed to initialize: {line or 'no response'}")
        _, rows, gene_count, patient_count = line.split("\t")
        genes, patients = [], []
        for _ in range(int(gene_count)):
            fields = self.process.stdout.readline().rstrip("\r\n").split("\t")
            if len(fields) != 6 or fields[0] != "GENE":
                self.process.terminate()
                raise RuntimeError("Query worker returned invalid gene metadata")
            genes.append({
                "id": int(fields[1]), "name": fields[2], "count": int(fields[3]),
                "pos_min": int(fields[4]), "pos_max": int(fields[5]),
            })
        for _ in range(int(patient_count)):
            fields = self.process.stdout.readline().rstrip("\r\n").split("\t", 2)
            if len(fields) != 3 or fields[0] != "PATIENT":
                self.process.terminate()
                raise RuntimeError("Query worker returned invalid patient metadata")
            patients.append({"id": int(fields[1]), "name": fields[2]})
        self.metadata = {
            "rows": int(rows),
            "gene_count": int(gene_count),
            "patient_count": int(patient_count),
            "position_max": (1 << 28) - 1,
            "genes": sorted(genes, key=lambda gene: (-gene["count"], gene["name"])),
            "patients": patients,
            "methods": [
                {"id": method_id, "label": METHOD_LABELS[method_id]}
                for method_id in METHOD_LABELS
            ],
            "consequences": CONSEQUENCES,
            "significance": SIGNIFICANCE,
            "af_limits": list(AF_LIMITS),
            "timing": "One warm-up and five serial repetitions in randomized method order; median engine time.",
        }

    @staticmethod
    def _parse_row(field, metadata):
        rows = []
        for encoded in filter(None, field.split(";")):
            values = encoded.split(":")
            if len(values) != 8:
                raise RuntimeError("Query worker returned a malformed row")
            row, patient, gene, pos, cons, clnsig, afb = map(int, values[:7])
            rows.append({
                "row": row,
                "patient": patient,
                "patient_name": metadata["patients"][patient]["name"],
                "gene": metadata["genes_by_id"][gene],
                "position": pos,
                "consequence": CONSEQUENCES[cons],
                "significance": SIGNIFICANCE[clnsig],
                "af_bucket": afb,
                "af": float(values[7]),
            })
        return rows

    def run_query(self, query, emit):
        command = "\t".join(map(str, engine_fields(query, self.metadata))) + "\n"
        results = {}
        with self.lock:
            if self.process.poll() is not None:
                raise RuntimeError("C++ query engine stopped unexpectedly")
            self.process.stdin.write(command)
            self.process.stdin.flush()
            while True:
                line = self.process.stdout.readline()
                if not line:
                    raise RuntimeError("C++ query engine closed its output")
                fields = line.rstrip("\r\n").split("\t")
                if fields[0] == "ERROR":
                    raise QueryError(fields[1] if len(fields) > 1 else "Query rejected by C++ engine")
                if fields[0] == "DONE":
                    break
                if fields[0] != "METHOD" or len(fields) != 9:
                    raise RuntimeError(f"Unexpected C++ query response: {line[:200]}")
                method_id = fields[1]
                rows = self._parse_row(fields[5], self.metadata)
                stats = {
                    "consequences": [int(item) for item in fields[6].split(",")],
                    "significance": [int(item) for item in fields[7].split(",")],
                    "patients": {
                        int(item.split(":", 1)[0]): int(item.split(":", 1)[1])
                        for item in filter(None, fields[8].split(","))
                    },
                }
                result = {
                    "method": method_id,
                    "label": METHOD_LABELS[method_id],
                    "latency_us": float(fields[2]),
                    "count": int(fields[3]),
                    "checksum": fields[4],
                    "rows": rows,
                    "stats": stats,
                }
                results[method_id] = result
                emit(result)
        if set(results) != set(METHOD_LABELS):
            raise RuntimeError("C++ query engine did not return every method")
        baseline = min(
            (results[method_id] for method_id in METHOD_LABELS if method_id != "proposed"),
            key=lambda result: result["latency_us"],
        )
        proposed = results["proposed"]
        for result in results.values():
            if result["count"] != proposed["count"] or result["checksum"] != proposed["checksum"]:
                raise RuntimeError(f"Correctness mismatch for method {result['method']}")
        return results, baseline, proposed

    def close(self):
        if self.process.poll() is None:
            self.process.terminate()
            try:
                self.process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                self.process.kill()
                self.process.wait()


engine = None


@asynccontextmanager
async def lifespan(_app):
    global engine
    engine = CxxEngine()
    engine.metadata["genes_by_id"] = {
        gene["id"]: gene["name"] for gene in engine.metadata["genes"]
    }
    yield
    engine.close()
    engine = None


app = FastAPI(title="Variant Index Lab", lifespan=lifespan)


@app.get("/")
async def index():
    return FileResponse(PAGE)


@app.get("/benchmark-figures/{filename}")
async def benchmark_figure(filename: str):
    if filename not in BENCHMARK_FIGURES:
        raise HTTPException(status_code=404, detail="Benchmark chart not found")
    path = FIGURES_PATH / filename
    if not path.is_file():
        raise HTTPException(status_code=503, detail="Benchmark chart is unavailable")
    return FileResponse(path, media_type="image/png")


@app.get("/api/metadata")
async def metadata():
    if engine is None:
        return JSONResponse({"error": "Query engine is starting"}, status_code=503)
    return {key: value for key, value in engine.metadata.items() if key != "genes_by_id"}


@app.get("/healthz")
async def health():
    ready = engine is not None and engine.process.poll() is None
    return JSONResponse(
        {"status": "ok" if ready else "starting"},
        status_code=200 if ready else 503,
    )


async def _handle_query(websocket: WebSocket, message):
    if not isinstance(message, dict):
        raise QueryError("WebSocket message must be a JSON object")
    if "question" in message:
        question = message["question"]
        if not isinstance(question, str) or len(question) > MAX_BODY_CHARS:
            raise QueryError(f"Question must be a string under {MAX_BODY_CHARS} characters")
        query = await asyncio.to_thread(parse_question, question, engine.metadata)
        source = "Ollama" if os.environ.get("OLLAMA_MODEL") else "local rule parser"
    elif "query" in message:
        question = ""
        query = validate_query(message["query"], engine.metadata)
        source = "structured form"
    else:
        raise QueryError("Send a natural-language question or a structured query")

    baseline_id = message.get("baseline_method", "bitmap")
    proposed_id = message.get("proposed_method", "proposed")
    if not isinstance(baseline_id, str) or (
        baseline_id != "fastest" and (baseline_id not in METHOD_LABELS or baseline_id == "proposed")
    ):
        raise QueryError("Select an existing index for the left comparison panel")
    if not isinstance(proposed_id, str) or proposed_id not in ("proposed", "hash"):
        raise QueryError("Select the proposed index or hash partition for the right panel")
    all_methods = message.get("all_methods", False)
    if not isinstance(all_methods, bool):
        raise QueryError("all_methods must be a boolean")

    await websocket.send_json({
        "event": "parsed_query",
        "question": question,
        "source": source,
        "query": query,
    })
    loop = asyncio.get_running_loop()
    events = asyncio.Queue()

    def emit(result):
        loop.call_soon_threadsafe(events.put_nowait, result)

    sent_sides = set()

    async def send_method(result, side):
        await websocket.send_json({"event": "method_done", "side": side, **result})
        sent_sides.add(side)

    task = asyncio.create_task(asyncio.to_thread(engine.run_query, query, emit))
    while not task.done():
        try:
            result = await asyncio.wait_for(events.get(), timeout=0.1)
            if all_methods:
                side = "baseline" if result["method"] == baseline_id else (
                    "proposed" if result["method"] == proposed_id else "leaderboard"
                )
                await send_method(result, side)
            elif result["method"] == proposed_id:
                await send_method(result, "proposed")
            elif baseline_id != "fastest" and result["method"] == baseline_id:
                await send_method(result, "baseline")
        except asyncio.TimeoutError:
            pass
    results, fastest_existing, _fastest_proposed = await task
    while not events.empty():
        result = events.get_nowait()
        if all_methods:
            side = "baseline" if result["method"] == baseline_id else (
                "proposed" if result["method"] == proposed_id else "leaderboard"
            )
            await send_method(result, side)
        elif result["method"] == proposed_id:
            await send_method(result, "proposed")
        elif baseline_id != "fastest" and result["method"] == baseline_id:
            await send_method(result, "baseline")

    left = fastest_existing if baseline_id == "fastest" else results[baseline_id]
    right = results[proposed_id]
    if "baseline" not in sent_sides:
        await send_method(left, "baseline")
    if "proposed" not in sent_sides:
        await send_method(right, "proposed")
    winner = min((left, right), key=lambda result: result["latency_us"])
    await websocket.send_json({
        "event": "winner",
        "method": winner["method"],
        "label": winner["label"],
        "left_method": left["method"],
        "left_time_us": left["latency_us"],
        "right_method": right["method"],
        "right_time_us": right["latency_us"],
        "speedup": max(left["latency_us"], right["latency_us"])
                    / max(min(left["latency_us"], right["latency_us"]), 0.000001),
        "same_results": left["count"] == right["count"] and left["checksum"] == right["checksum"],
        "fastest_existing": {
            "method": fastest_existing["method"],
            "label": fastest_existing["label"],
            "latency_us": fastest_existing["latency_us"],
        },
        "fastest_proposed": {
            "method": fastest_proposed["method"],
            "label": fastest_proposed["label"],
            "latency_us": fastest_proposed["latency_us"],
        },
    })
    summary = summarize_rows(
        right["rows"], right["stats"], engine.metadata, right["count"]
    )
    deterministic_text = phrase_summary(summary)
    try:
        answer = await asyncio.to_thread(phrase_with_ollama, summary)
        summary_source = "Ollama phrasing over returned counts and rows" if answer else "computed from exact result aggregates"
    except QueryError as error:
        answer = None
        summary_source = f"computed from exact result aggregates; Ollama summary failed: {error}"
    await websocket.send_json({
        "event": "summary",
        "text": answer or deterministic_text,
        "source": summary_source,
        "summary": summary,
    })


@app.websocket("/ws")
async def websocket_endpoint(websocket: WebSocket):
    await websocket.accept()
    if engine is None:
        await websocket.send_json({"event": "error", "message": "Query engine is starting"})
        await websocket.close(code=1013)
        return
    await websocket.send_json({
        "event": "ready",
        "metadata": {key: value for key, value in engine.metadata.items() if key != "genes_by_id"},
        "llm_enabled": bool(os.environ.get("OLLAMA_MODEL")),
    })
    try:
        while True:
            message = await websocket.receive_json()
            try:
                await _handle_query(websocket, message)
            except QueryError as error:
                await websocket.send_json({"event": "error", "message": str(error)})
            except (OSError, RuntimeError, subprocess.SubprocessError) as error:
                await websocket.send_json({"event": "error", "message": f"Query service error: {error}"})
    except WebSocketDisconnect:
        return
