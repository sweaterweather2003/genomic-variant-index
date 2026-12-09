# Parallel Multi-Attribute Indexing for Genomic Variant Databases (VCF)

A DBMS-internals project: a **skew-aware, partitioned, multi-attribute variant index with parallel build and query
execution**, plus a **comparison harness** that benchmarks it against five existing approaches and reports which one
retrieves fastest.

```
VCF rows (patient x variant)  ->  skew-aware partitioner  ->  P*k shared-nothing partitions
                                                              |  clustered rows by (gene,pos)
                                                              |  B+tree on (gene,pos)
                                                              |  posting lists: consequence, significance
                                                              |  sorted patient array
query -> gene directory (route) -> per-partition cost-based access path -> verify -> merge
                                   (tasks scheduled dynamically on a thread pool)
```

## 1. Project structure

```
genomic-variant-index/
├── README.md                 this file
├── Makefile                  make | make run | make verify
├── src/
│   ├── common.hpp            Record layout, Query model, composite 64-bit key, Result checksum
│   ├── vcf_loader.hpp        flattened-VCF parser (GENE / CSQ / CLNSIG / AF in INFO)
│   ├── bptree.hpp            B+ tree: insert with splits, bulk load, range scan
│   ├── lsm.hpp               LSM-tree: memtable, sorted runs, size-tiered compaction, gene Bloom filters
│   ├── baselines.hpp         FullScan, non/clustered CompositeBPT, LSMComposite, MultiIndexBitmap
│   ├── threadpool.hpp        fork/join pool with dynamic task hand-out (morsel-style)
│   ├── partitioner.hpp       hash partitioner (skew-unaware) and SKEW-AWARE partitioner
│   ├── pindex.hpp            THE PROPOSED INDEX (partitions, planner, parallel executor)
│   ├── workload.hpp          7 query families
│   ├── bench.cpp             verification, latency, throughput, skew sweep, scaling model
│   └── memory_bench.cpp      one-method process for OS peak-RSS measurements
├── scripts/
│   ├── gen_vcf.py            synthetic Zipf-skewed cohort VCF generator
│   ├── flatten_vcf.py        per-ALT, per-carrier flattening of annotated multi-sample VCF
│   ├── prepare_real_data.sh  sample selection, AF fill, SnpEff, ClinVar, flatten
│   ├── analyze.py            ranking, speed-ups, summary.md, figures
│   ├── run_thread_scaling.py measured proposed-index worker scaling
│   ├── repeat_bench.py       repeated runs with 95% confidence intervals
│   ├── measure_memory.py     isolated OS peak-RSS measurement
│   └── run_all.sh            one-shot pipeline
├── tests/                    partition bound, B+Tree equivalence, routing, VCF flattening
├── web/                      FastAPI/WebSocket API, grounded parser, responsive comparison UI
├── Dockerfile                web service image with a real, sampled 1000 Genomes chr22 dataset
├── docs/RESEARCH_PAPERS.md   reading list + where to get the papers
├── data/                     generated VCF (not committed)
├── results/                  CSVs, summary.md, figures/*.png  (from the run reported below)
└── render.yaml               Render web-service configuration
```

## 2. Quick start

```bash
# needs: g++ (C++17), python3 with numpy, pandas, matplotlib
make                              # builds build/bench
make test                         # analytic/index tests and VCF flattener tests
python3 scripts/gen_vcf.py        # 1M rows, 2000 patients, 2000 genes, Zipf s=1.0  (~100 MB)
make verify                       # every method must equal a full scan, with 4 threads, parallel path forced
./scripts/run_all.sh 1000000      # full benchmark with ALL cores + analysis
```

Useful flags of `build/bench`:
`--threads T` worker threads (default: all cores) | `--design-p P` partitions are designed for P workers (default max(T,8)) |
`--k K` over-decomposition factor (default 4, so P*K partitions) | `--par-threshold N` candidate rows below which a query runs inline |
`--reps R` repetitions per query | `--seed S` workload seed | `--max-rows N` | `--vcf FILE`.
Scale experiments: `gen_vcf.py --rows 4000000 --zipf-s 1.3`.

### Measurements and repeatability
```bash
# 10 independent benchmark processes, same query seed; reports run-level mean +/- 95% Student-t CI
python3 scripts/repeat_bench.py --vcf data/variants.vcf --runs 10 --threads 8 --seed 7

# Measured query latency at T=1,2,4,8 with one fixed partition design
python3 scripts/run_thread_scaling.py --vcf data/variants.vcf --threads 1,2,4,8

# OS peak RSS per method; each method is built in a separate process
make build/memory_bench
python3 scripts/measure_memory.py --vcf data/variants.vcf --threads 8
```
The scaling CSV contains measured per-query-family latency for the proposed index with its worker pool enabled.
The memory CSV reports total process peak RSS (dataset plus index) from `getrusage`/Windows peak working set; the
`index_mb` column remains a structural estimate and is not an OS measurement.

### Web comparison demo
The web app is a separate service. A persistent C++ worker loads all indexes once at startup and serves newline-delimited
queries over stdin/stdout. FastAPI serves the UI and streams `parsed_query`, `method_done`, `winner`, and `summary` events
over WebSocket. The UI can auto-select the fastest existing baseline, choose a particular method, or show the leaderboard.
Queries are warmed once, then each method is timed five times in randomized serial order; row details and full-result
aggregates are collected in a separate untimed pass. The local rule-based natural-language parser works without a key;
set `OLLAMA_URL` and `OLLAMA_MODEL` to use an Ollama model for structured-query parsing and grounded result phrasing.
The local demo can use generated data, but the Render image prepares a deterministic subset of public 1000 Genomes
high-coverage chr22 data: 500 selected samples (seed 42), annotated with SnpEff GRCh38.p14 and ClinVar, then capped at
50,000 carrier-variant rows with balanced per-sample representation. The web service queries that capped real-data file.
Deployment charts are benchmarked using at most the first 10,000 rows of that file. The skew-sweep graph uses a synthetic
workload, and the modelled-scaling graph is a scheduling model rather than a wall-clock measurement. Render timings are
illustrative, not paper results.

Run locally where GCC and Python 3 are installed:
```bash
python3 -m pip install -r requirements.txt
python3 scripts/run_all.py --rows 50000 --threads 2  # generate/refresh local benchmark graphs
make build/query_worker
make web                         # creates data/demo.vcf if absent, then starts the UI
```
Open `http://localhost:10000`. To run with more rows, create a demo VCF first:
```bash
python3 scripts/gen_demo_vcf.py --rows 100000 --out data/demo.vcf
make build/query_worker
make web
```
The graph selector reads `results/figures/*.png`. `run_all.py` reuses `data/variants.vcf` if it already exists, so the
local charts may reflect that file rather than the 50,000-row web-demo VCF.

Deploy to Render:
1. Push the repository to a GitHub repository you control.
2. In Render, choose **New → Blueprint**, select that repository, and deploy its `render.yaml` configuration.
   Render builds the Docker image, downloads the public chr22 and ClinVar files plus SnpEff GRCh38.p14, prepares the
   500-sample subset, and generates benchmark charts. This adds substantial build time and memory/disk use; a Free-plan
   build may time out or run out of resources. The final service image contains the capped 50,000-row subset and charts,
   not the raw VCF or annotation database.
3. Open the Render service URL. The service health endpoint is `/healthz`.

To try the same container locally, install Docker Desktop and run:
```bash
docker build -t genomic-variant-index-demo .
docker run --rm -p 10000:10000 genomic-variant-index-demo
```

For local Ollama parsing and result phrasing, start Ollama and configure `OLLAMA_URL` and `OLLAMA_MODEL` before `make web`.
Without those variables the structured form and local parser work normally. The generated answer is grounded in the
engine's full-result aggregates plus the displayed rows; it does not consult an external genomic knowledge/vector store.
Such a knowledge RAG layer is a separate optional feature, not part of the index timing comparison. Only use public or
appropriately de-identified genomic data in public deployments.

## 2a. Running in VS Code (Windows / macOS / Linux)

1. **Install**: VS Code + the *C/C++* (ms-vscode.cpptools) and *Python* extensions, a C++17 compiler with GCC/Clang
   (`g++`), and Python 3 with `pip install -r requirements.txt`.
   * **Windows:** use **WSL** (Ubuntu) with the VS Code *WSL* extension (recommended), or MSYS2/MinGW-w64 with POSIX threads.
     MSVC (`cl.exe`) is **not** supported (the code uses GCC/Clang builtins).
   * macOS: `xcode-select --install`.  Ubuntu/WSL: `sudo apt install g++ python3-pip`.
2. **Open the folder** `genomic-variant-index` in VS Code (File -> Open Folder).
3. **Terminal -> Run Task...** and run in order: `2. Generate data (1M rows)` -> `3. Verify correctness` ->
   `4. Run full benchmark (all cores)` -> `5. Analyze + make charts`. (`Ctrl+Shift+B` builds.)
4. Or in one command from the VS Code terminal: `python scripts/run_all.py` (works on every OS).
5. Debug: open `src/pindex.hpp`, set a breakpoint, press **F5** (`Debug bench (100k rows, verify only)`; needs the data file first).
6. Results appear in `results/summary.md` and `results/figures/*.png` (right-click the .md -> *Open Preview*).

Numbers will differ a little from the tables below on your machine (different CPU, more cores, run-to-run noise).

### Using real VCFs
```bash
# Requires bcftools (with +fill-tags), bgzip, Java, a matching SnpEff database,
# and an indexed ClinVar VCF for the same genome build.
CLINVAR_VCF=/path/clinvar.vcf.gz SNPEFF_DB=GRCh38.p14 \
  SNPEFF_JAR=/path/snpEff.jar SNPEFF_CONFIG=/path/snpEff.config \
  bash scripts/prepare_real_data.sh [input.vcf[.gz]] [output-dir]
./build/bench --vcf data/real/real_flat.vcf
```
The pipeline deterministically samples 50 individuals (`SAMPLE_COUNT` and `SAMPLE_SEED` override the defaults),
fills AF from those samples, annotates with SnpEff and ClinVar, and records the sample list and pipeline metadata.
The flattener reads every relevant ANN entry, excludes intergenic pseudo-genes, matches annotations/frequencies to each
ALT allele, and emits one observation per carried ALT allele. Its one-gene-per-row data model retains the most severe
matching gene consequence when a variant has multiple gene annotations.
Limits of the packed key: < 4,194,304 rows, < 16,384 genes, positions < 2^28. For bigger data raise `ROW_BITS`/`POS_BITS` in
`common.hpp` or switch to a 128-bit key.

## 3. The compared methods

| # | Method | What it represents |
|---|---|---|
| 1 | Full scan | grep / `bcftools view` over the raw rows |
| 2 | B+Tree (gene,pos) | one non-clustered composite index in a classic RDBMS; row ids point into the patient-major heap |
| 3 | Clustered B+Tree (gene,pos) | composite B+Tree over a gene/position-clustered copy of the rows |
| 4 | LSM-Tree (gene,pos) | RocksDB / Bigtable-style store: memtable, tiered sorted runs, fence keys, gene Bloom filters |
| 5 | Multi-index + bitmap AND | one B+tree per attribute, bitmaps intersected, then heap fetch (PostgreSQL BitmapAnd style) |
| 6 | Parallel hash-partition | same partition design as the proposal but `hash(gene) % P` (skew-**un**aware): ablation |
| 7 | **PROPOSED** | skew-aware partitioning + multi-attribute access paths + parallel build/query |

Methods 2-5 fall back to a full scan when the query has no gene (index unusable), as an optimizer would.
Every result is checked against the full scan by count **and** checksum of row ids (`make verify`).

### Proposed design in one page
* **Skew-aware partitioner** (`partitioner.hpp`): count variants per gene; `target = N / (P*k)`; any gene with more than
  `target` rows is cut into equal-depth *position ranges*; chunks and light genes are bin-packed with LPT (largest first onto the
  least-loaded partition). A gene directory stores `(partition, pos_min, pos_max)` so region queries touch only overlapping pieces.
* **Partition** (`pindex.hpp`): rows clustered by (gene,pos) -> a gene/region is one contiguous slice; B+tree locates the slice;
  posting lists for consequence and significance and a sorted patient array give alternative driving paths.
* **Per-partition cost-based planner**: clip every candidate list to the gene slice, drive from the cheapest, verify the other
  predicates on the contiguous rows (a small System-R-style access-path selection, Selinger 1979).
* **Parallel execution**: partitions are tasks handed out dynamically (`ThreadPool::parallel_for`); a cheap estimate sends tiny
  queries down an inline path so dispatch overhead never dominates. Index build is parallel per partition.

## 4. Results (this repository's run)

The numeric snapshot below predates the clustered-B+Tree baseline and the new scaling/repeated-run/memory scripts.
Regenerate it with `make run` before using its comparison claims; use the commands above for measured scaling, confidence
intervals, and OS peak RSS.

**Environment: 1 CPU core (sandbox), 1,000,000 rows, 2,000 genes, 2,000 patients, Zipf s = 1.0 (top gene = 12.2 % of all
variants, top-10 = 35.8 %), 1 thread.** Mean microseconds per query, best of 3 repetitions per query.
Full tables: `results/summary.md`; charts: `results/figures/`.

| Query family | Full scan | B+Tree | LSM | Multi-index+bitmap | Parallel hash-part. | **PROPOSED** | best existing -> proposed |
|---|---|---|---|---|---|---|---|
| A heavy gene (60k rows) | 1035 | 406 | 288 | 525 | 147 | 147 | 2.0x |
| B tail gene (187 rows) | 1012 | 0.8 | 0.9 | 15.9 | 0.5 | 0.5 | 1.4x (ns-scale tie) |
| C heavy-gene region | 1213 | 26.0 | 20.5 | 72.6 | 12.8 | 12.3 | 1.7x |
| D gene + LoF + (L)P + AF<1% | 1079 | 173 | 138 | 912 | 6.9 | 6.9 | 20x |
| E cohort-wide multi-attribute | 3464 | 3316 | 3441 | 1044 | 230 | 240 | 4.4x |
| F one patient | 1767 | 1577 | 1510 | 13.7 | 2.0 | 3.5 | 4.0x |
| G gene + patient | 1094 | 247 | 181 | 106 | 0.17 | 0.22 | 482x |
| **Geometric mean** | 1373 | 152 | 133 | 135 | **6.6** | **7.4** | **17.9x** |

Throughput on the mixed 880-query workload (1 client thread): full scan 720 q/s, B+Tree 1.6k, LSM 1.7k,
multi-index 3.6k, **proposed 27k q/s**, hash-partition 33k q/s.
Build: B+Tree 0.32 s, LSM 0.35 s, multi-index 0.60 s, proposed 0.65 s (plus a 24 MB clustered copy of the rows; ~29 MB of indexes vs 92 MB for the multi-index).

**Skew experiment (straggler factor = slowest worker / ideal, 16 workers, measured on the partition loads):**

| Zipf s | top gene share | hash(gene) | skew-aware |
|---|---|---|---|
| 0.0 | 0.1 % | 1.01x | 1.00x |
| 0.8 | 5.5 % | 1.58x | 1.00x |
| 1.0 | 12.2 % | 2.49x | 1.00x |
| 1.2 | 22.3 % | 3.89x | 1.00x |
| 1.5 | 39.0 % | 6.37x | 1.00x |

**Modelled parallel scaling of a heavy-gene lookup** (task costs measured, finish time computed by ideal list scheduling;
*not* wall-clock): hash partitioning stays flat at ~142-150 us for 1-32 workers because the mega-gene is one task; skew-aware
goes 143 us (1 worker) -> 132 (4) -> 66 (8) -> 36 (16) -> 18 us (32), i.e. about 8x faster at 32 workers (ideal upper bound).

## 5. What these results do and do NOT show (read before writing your report)

**Supported by the pre-extension measurement snapshot (without the clustered baseline)**
* Against scan, non-clustered B+Tree, LSM, and multi-index bitmap AND, the proposed index is fastest or tied on all 7 query
  families and **about 18x faster on the geometric mean** (16.7x and 17.9x in two independent runs); these values must be regenerated
  with the clustered baseline before making a comparative claim.
* Single-attribute gene lookups are *not* where it wins big: B+Tree and LSM are already near-optimal for a tail-gene lookup (sub-microsecond ties).
* Under Zipf skew, hash partitioning produces a straggler (2.5x at s = 1.0, 6.4x at s = 1.5); the skew-aware partitioner stays at 1.00x.
* Correctness: 0 mismatches over all (query, method) pairs, also with 4 threads and the parallel path forced on.

**Not shown / limitations (be explicit about them)**
* **The sandbox had one CPU core, so no real multi-core wall-clock speed-up was measured.** The measured ~17x comes from the
  *index design* (clustered partitions + multi-attribute access paths), not from threads. Parallel benefits are shown only through
  load-balance measurements and the *modelled* scaling. Run `./scripts/run_all.sh` on a multi-core machine to measure real
  speed-up; expect dispatch and memory-bandwidth overhead that the model ignores.
* With 1 thread, the skew-unaware hash variant is statistically **tied** with (even slightly ahead of) the skew-aware one
  (geo-mean 6.6 vs 7.4 us, which is within run-to-run noise on this machine; skew-aware pays for probing 32 instead of 8 partitions on patient lookups, F 3.5 vs 2.0 us).
  Skew-awareness is a parallel property and must be demonstrated with multiple workers.
* Run-to-run noise (three runs): per-method medians agree within a few percent, but the sub-25 us families (C, F, G) varied up to about +/-50 %.
  Differences between the two partitioned variants on those families are noise. Repeat 5+ times and report confidence intervals.
* Fairness caveats: the current checked-in numeric snapshot uses non-clustered B+Tree/LSM/bitmap baselines over a patient-major heap,
  while the proposal stores a re-clustered copy of rows. A clustered composite B+Tree is now implemented and must be included in regenerated comparisons.
  Everything is in-memory; no disk I/O, buffer pool or compression was modelled. Data are synthetic (real gene symbols/chromosomes, synthetic
  coordinates and counts); validate on 1000 Genomes / gnomAD / ClinVar before claiming clinical relevance.
* Read-mostly design: the proposed index is bulk-built; incremental inserts would go to a delta partition (not implemented).

**Historical thesis sentence (not updated for the clustered baseline):** *"On a Zipf-skewed cohort of 1M variants, a skew-aware partitioned multi-attribute index
answered 7 representative precision-medicine queries about 17x faster (geometric mean, 16.7-17.9x over two runs) than the best of scan/B+Tree/LSM/multi-index,
with the largest gains on cross-attribute queries; hash partitioning leaves a 2.5x straggler at s = 1.0 whereas skew-aware
partitioning is balanced, so the design's parallel scalability on heavy genes is not limited by the largest gene."*

## 6. Ideas to extend (good for a longer report)
1. Add NUMA pinning and a work-stealing queue to the measured scaling experiment.
2. Replace posting lists with Roaring bitmaps and add an ART (string keys) baseline.
3. Concurrent ingest: delta partition + background merge (LSM-style) with Lehman-Yao latching.
4. Adaptive repartitioning when the query workload (not just data) is skewed (hot genes such as BRCA1/TP53).
5. Disk-resident version: page cache, compressed columns, cold-start I/O measurements.
6. Validate on larger 1000 Genomes / gnomAD cohorts; the packed key currently limits the index to 4,194,303 rows.
