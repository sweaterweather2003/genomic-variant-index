#!/usr/bin/env bash
# One-shot pipeline: generate data -> build -> verify -> benchmark -> analyse.
# usage: scripts/run_all.sh [rows] [threads] [seed]     (threads default = all cores)
set -euo pipefail
cd "$(dirname "$0")/.."
ROWS=${1:-1000000}
THREADS=${2:-$(nproc)}
SEED=${3:-7}
make -s
[ -f data/variants.vcf ] || python3 scripts/gen_vcf.py --rows "$ROWS" --out data/variants.vcf
echo "### thread-safety / correctness check (4 threads, parallel path forced)"
./build/bench --vcf data/variants.vcf --threads 4 --par-threshold 0 --seed "$SEED" --verify-only
echo "### full benchmark with $THREADS thread(s)"
./build/bench --vcf data/variants.vcf --threads "$THREADS" --seed "$SEED" --out results
python3 scripts/analyze.py > /dev/null
echo "Open results/summary.md and results/figures/*.png"
