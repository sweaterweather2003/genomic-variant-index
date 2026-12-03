"""Grounded natural-language parsing, query validation, and result summaries."""
import json
import os
import re
import urllib.error
import urllib.request

CONSEQUENCES = [
    "synonymous_variant", "missense_variant", "intron_variant",
    "splice_region_variant", "stop_gained", "frameshift_variant",
    "3_prime_UTR_variant", "other",
]
SIGNIFICANCE = [
    "Benign", "Likely_benign", "Uncertain_significance",
    "Likely_pathogenic", "Pathogenic",
]
AF_LIMITS = (0.001, 0.01, 0.05, 1.0)
CONS_MASKS = {name: 1 << index for index, name in enumerate(CONSEQUENCES)}
CLN_MASKS = {name: 1 << index for index, name in enumerate(SIGNIFICANCE)}


class QueryError(ValueError):
    pass


def _integer(value, name, maximum=None):
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise QueryError(f"{name} must be a non-negative integer")
    if maximum is not None and value >= maximum:
        raise QueryError(f"{name} is outside the dataset range")
    return value


def validate_query(value, metadata):
    if not isinstance(value, dict):
        raise QueryError("Query must be an object")
    allowed = {"gene", "pos_lo", "pos_hi", "cons", "clnsig", "af_max", "patient"}
    extra = set(value) - allowed
    if extra:
        raise QueryError(f"Unknown query field(s): {', '.join(sorted(extra))}")
    genes_by_name = {gene["name"].casefold(): gene for gene in metadata["genes"]}
    gene = value.get("gene")
    if gene is not None:
        if not isinstance(gene, str) or gene.casefold() not in genes_by_name:
            raise QueryError(f"Unknown gene: {gene}")
        gene = genes_by_name[gene.casefold()]["name"]

    pos_lo = value.get("pos_lo", 0)
    pos_hi = value.get("pos_hi", metadata["position_max"])
    pos_lo = _integer(pos_lo, "pos_lo")
    pos_hi = _integer(pos_hi, "pos_hi")
    if pos_hi > metadata["position_max"] or pos_lo > pos_hi:
        raise QueryError("Position range must be ordered and within the supported coordinate range")

    cons = value.get("cons", [])
    clnsig = value.get("clnsig", [])
    if not isinstance(cons, list) or any(item not in CONSEQUENCES for item in cons):
        raise QueryError("consequence filters contain an unknown value")
    if not isinstance(clnsig, list) or any(item not in SIGNIFICANCE for item in clnsig):
        raise QueryError("significance filters contain an unknown value")
    if len(set(cons)) != len(cons) or len(set(clnsig)) != len(clnsig):
        raise QueryError("query filters must not contain duplicate values")

    af_max = value.get("af_max")
    if af_max is not None:
        if isinstance(af_max, bool) or not isinstance(af_max, (int, float)):
            raise QueryError("af_max must be a number or null")
        af_max = float(af_max)
        if af_max not in AF_LIMITS:
            raise QueryError("af_max must be one of 0.001, 0.01, 0.05, or 1.0")

    patient = value.get("patient")
    if patient is not None:
        if isinstance(patient, str):
            patient_map = {item["name"].casefold(): item["id"] for item in metadata["patients"]}
            if patient.casefold() not in patient_map:
                raise QueryError(f"Unknown patient: {patient}")
            patient = patient_map[patient.casefold()]
        else:
            patient = _integer(patient, "patient", metadata["patient_count"])

    return {
        "gene": gene,
        "pos_lo": pos_lo,
        "pos_hi": pos_hi,
        "cons": list(cons),
        "clnsig": list(clnsig),
        "af_max": af_max,
        "patient": patient,
    }


def engine_fields(query, metadata):
    genes_by_name = {gene["name"]: gene["id"] for gene in metadata["genes"]}
    af_index = 3 if query["af_max"] is None else AF_LIMITS.index(query["af_max"])
    return [
        -1 if query["gene"] is None else genes_by_name[query["gene"]],
        query["pos_lo"],
        query["pos_hi"],
        sum(CONS_MASKS[item] for item in query["cons"]) if query["cons"] else 255,
        sum(CLN_MASKS[item] for item in query["clnsig"]) if query["clnsig"] else 31,
        af_index,
        -1 if query["patient"] is None else query["patient"],
    ]


def _schema(metadata):
    return {
        "type": "object",
        "additionalProperties": False,
        "properties": {
            "gene": {
                "type": ["string", "null"],
                "enum": [gene["name"] for gene in metadata["genes"]] + [None],
            },
            "pos_lo": {"type": "integer", "minimum": 0, "maximum": metadata["position_max"]},
            "pos_hi": {"type": "integer", "minimum": 0, "maximum": metadata["position_max"]},
            "cons": {"type": "array", "items": {"type": "string", "enum": CONSEQUENCES}},
            "clnsig": {"type": "array", "items": {"type": "string", "enum": SIGNIFICANCE}},
            "af_max": {"type": ["number", "null"], "enum": list(AF_LIMITS) + [None]},
            "patient": {
                "type": ["integer", "null"],
                "enum": list(range(metadata["patient_count"])) + [None],
            },
        },
        "required": ["gene", "pos_lo", "pos_hi", "cons", "clnsig", "af_max", "patient"],
    }


def parse_with_ollama(question, metadata):
    model = os.environ.get("OLLAMA_MODEL")
    if not model:
        return None
    endpoint = os.environ.get("OLLAMA_URL", "http://127.0.0.1:11434").rstrip("/")
    payload = {
        "model": model,
        "stream": False,
        "format": _schema(metadata),
        "prompt": (
            "Convert the user's genomic cohort query into the required JSON object. "
            "Only select gene symbols from the schema. Map loss-of-function / LoF to "
            "stop_gained and frameshift_variant. Map rare to af_max 0.01. Map pathogenic "
            "to Pathogenic and likely pathogenic to Likely_pathogenic. Do not infer fields "
            "that the user did not request. Use empty arrays and null for optional fields "
            "when absent. For absent position bounds, use 0 and the maximum coordinate. "
            "Patient IDs map to names here: "
            f"{json.dumps(metadata['patients'])}. "
            f"Question: {question}"
        ),
    }
    request = urllib.request.Request(
        endpoint + "/api/generate",
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    try:
        with urllib.request.urlopen(request, timeout=60) as response:
            result = json.loads(response.read())
        parsed = json.loads(result["response"])
    except (OSError, KeyError, TypeError, ValueError, urllib.error.URLError) as error:
        raise QueryError(f"Ollama query parsing failed: {error}") from error
    return validate_query(parsed, metadata)


def parse_with_rules(question, metadata):
    if not isinstance(question, str) or not question.strip():
        raise QueryError("Enter a question or use the structured query form")
    text = question.strip()
    lowered = text.casefold()
    genes = sorted(metadata["genes"], key=lambda item: len(item["name"]), reverse=True)
    matches = [
        gene for gene in genes
        if re.search(rf"(?<![A-Za-z0-9_]){re.escape(gene['name'])}(?![A-Za-z0-9_])",
                     text, re.IGNORECASE)
    ]
    if len(matches) > 1:
        raise QueryError("Question names more than one gene; query one gene at a time")
    explicit_gene = re.search(r"\bgene\s+([A-Za-z0-9_.-]+)", text, re.IGNORECASE)
    if explicit_gene and not any(
        explicit_gene.group(1).casefold() == item["name"].casefold() for item in genes
    ):
        raise QueryError(f"Unknown gene: {explicit_gene.group(1)}")
    if not matches:
        capitalized_gene = re.search(r"\bin\s+([A-Z][A-Za-z0-9_.-]+)\b", text)
        if capitalized_gene and not any(
            capitalized_gene.group(1).casefold() == item["name"].casefold() for item in genes
        ):
            raise QueryError(f"Unknown gene: {capitalized_gene.group(1)}")
    gene = matches[0]["name"] if matches else None
    cons = []
    if re.search(r"\b(loss[- ]of[- ]function|lof|truncating)\b", lowered):
        cons.extend(["stop_gained", "frameshift_variant"])
    else:
        phrases = [
            (r"\b(stop[- ]gained|stop codon|nonsense)\b", "stop_gained"),
            (r"\b(frameshift|frame shift)\b", "frameshift_variant"),
            (r"\b(missense)\b", "missense_variant"),
            (r"\b(synonymous|silent)\b", "synonymous_variant"),
            (r"\b(intron|intronic)\b", "intron_variant"),
            (r"\b(splice|splicing)\b", "splice_region_variant"),
            (r"\b(3['′-]?utr)\b", "3_prime_UTR_variant"),
        ]
        cons.extend(name for pattern, name in phrases if re.search(pattern, lowered))

    clnsig = []
    if "likely pathogenic" in lowered or "likely-pathogenic" in lowered:
        clnsig.append("Likely_pathogenic")
    elif "pathogenic" in lowered or "pathogenicity" in lowered:
        clnsig.append("Pathogenic")
    if "likely benign" in lowered or "likely-benign" in lowered:
        clnsig.append("Likely_benign")
    elif re.search(r"\bbenign\b", lowered):
        clnsig.append("Benign")
    if "uncertain significance" in lowered or "vus" in lowered:
        clnsig.append("Uncertain_significance")

    af_max = 0.01 if re.search(r"\b(rare|low[- ]frequency)\b", lowered) else None
    if "ultra-rare" in lowered or "very rare" in lowered:
        af_max = 0.001
    elif re.search(r"\b(common|frequent)\b", lowered):
        af_max = 0.05

    position = re.search(r"\b(?:chr[\w]+:)?(\d+)\s*[-–]\s*(\d+)\b", lowered)
    pos_lo, pos_hi = (int(position.group(1)), int(position.group(2))) if position else (
        0, metadata["position_max"]
    )
    patient = None
    patient_match = re.search(r"\bpatient\s+([A-Za-z0-9_.-]+)", text, re.IGNORECASE)
    if patient_match:
        patient_name = patient_match.group(1)
        patient_by_name = {item["name"].casefold(): item["id"] for item in metadata["patients"]}
        if patient_name.casefold() in patient_by_name:
            patient = patient_by_name[patient_name.casefold()]
        elif patient_name.isdigit() and int(patient_name) < metadata["patient_count"]:
            patient = int(patient_name)
        else:
            raise QueryError(f"Unknown patient: {patient_name}")
    return validate_query({
        "gene": gene, "pos_lo": pos_lo, "pos_hi": pos_hi,
        "cons": cons, "clnsig": clnsig, "af_max": af_max, "patient": patient,
    }, metadata)


def parse_question(question, metadata):
    parsed = parse_with_ollama(question, metadata)
    return parsed if parsed is not None else parse_with_rules(question, metadata)


def summarize_rows(rows, stats, metadata, total_count):
    consequences = [
        {"name": name, "count": stats["consequences"][index]}
        for index, name in enumerate(CONSEQUENCES)
        if stats["consequences"][index]
    ]
    significance = [
        {"name": name, "count": stats["significance"][index]}
        for index, name in enumerate(SIGNIFICANCE)
        if stats["significance"][index]
    ]
    top_patients = sorted(
        ({"id": patient, "name": metadata["patients"][patient]["name"], "count": count}
         for patient, count in stats["patients"].items()),
        key=lambda item: (-item["count"], item["id"]),
    )[:5]
    return {
        "total_count": total_count,
        "consequences": consequences,
        "significance": significance,
        "top_patients": top_patients,
        "displayed_rows": rows,
        "rows_truncated": total_count > len(rows),
    }


def phrase_summary(summary):
    if summary["total_count"] == 0:
        return "No records matched this query."
    consequence_text = ", ".join(
        f"{item['count']} {item['name']}" for item in summary["consequences"]
    ) or "no consequence breakdown"
    significance_text = ", ".join(
        f"{item['count']} {item['name']}" for item in summary["significance"]
    ) or "no significance breakdown"
    patient_text = ", ".join(
        f"{item['name']} ({item['count']})" for item in summary["top_patients"]
    ) or "none"
    suffix = " The table shows the first 50 matching rows." if summary["rows_truncated"] else ""
    return (
        f"Found {summary['total_count']} matching records. Consequences: {consequence_text}. "
        f"Clinical significance: {significance_text}. Most represented patients: {patient_text}."
        f"{suffix}"
    )


def phrase_with_ollama(summary):
    model = os.environ.get("OLLAMA_MODEL")
    if not model:
        return None
    endpoint = os.environ.get("OLLAMA_URL", "http://127.0.0.1:11434").rstrip("/")
    grounded_data = {
        "total_count": summary["total_count"],
        "consequences": summary["consequences"],
        "significance": summary["significance"],
        "top_patients": summary["top_patients"],
        "returned_rows": summary["displayed_rows"],
    }
    payload = {
        "model": model,
        "stream": False,
        "prompt": (
            "Write a concise, neutral description of these query results. Use only the exact "
            "counts and labels in the supplied JSON. Do not infer diagnoses, causation, risk, "
            "or facts about rows that were not supplied. State that only the first 50 rows "
            "are displayed when applicable. Data: " + json.dumps(grounded_data)
        ),
    }
    request = urllib.request.Request(
        endpoint + "/api/generate",
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    try:
        with urllib.request.urlopen(request, timeout=60) as response:
            result = json.loads(response.read())
        return result["response"].strip()
    except (OSError, KeyError, TypeError, ValueError, urllib.error.URLError) as error:
        raise QueryError(f"Ollama summary generation failed: {error}") from error
