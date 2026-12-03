#!/usr/bin/env python3
"""Measure proposed-index query latency at increasing worker counts.

The partition design is fixed at --design-p workers by default, so each run
changes execution parallelism without changing the index's partition layout.
"""
import argparse
import csv
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bench", default=os.path.join("build", "bench"))
    parser.add_argument("--vcf", default=os.path.join("data", "variants.vcf"))
    parser.add_argument("--threads", default="1,2,4,8",
                        help="comma-separated worker counts (default: 1,2,4,8)")
    parser.add_argument("--design-p", type=int, default=0,
                        help="fixed design worker count (default: largest --threads value)")
    parser.add_argument("--k", type=int, default=4)
    parser.add_argument("--par-threshold", type=int, default=0)
    parser.add_argument("--reps", type=int, default=3)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--runs-dir", default=os.path.join("results", "scaling_runs"))
    parser.add_argument("--output", default=os.path.join("results", "scaling_measured.csv"))
    args = parser.parse_args()

    try:
        counts = [int(value) for value in args.threads.split(",")]
    except ValueError:
        parser.error("--threads must be comma-separated positive integers")
    if not counts or any(value < 1 for value in counts) or len(set(counts)) != len(counts):
        parser.error("--threads must contain unique positive integers")
    design_p = args.design_p or max(counts)
    if design_p < max(counts):
        parser.error("--design-p must be at least the largest thread count")

    bench = args.bench if os.path.isabs(args.bench) else os.path.join(ROOT, args.bench)
    vcf = args.vcf if os.path.isabs(args.vcf) else os.path.join(ROOT, args.vcf)
    runs_dir = args.runs_dir if os.path.isabs(args.runs_dir) else os.path.join(ROOT, args.runs_dir)
    output = args.output if os.path.isabs(args.output) else os.path.join(ROOT, args.output)
    if not os.path.isfile(bench):
        parser.error(f"benchmark executable not found: {bench}")
    if not os.path.isfile(vcf):
        parser.error(f"VCF not found: {vcf}")

    rows = []
    for threads in counts:
        run_dir = os.path.join(runs_dir, f"threads-{threads}")
        os.makedirs(run_dir, exist_ok=True)
        command = [
            bench, "--vcf", vcf, "--out", run_dir, "--threads", str(threads),
            "--design-p", str(design_p), "--k", str(args.k),
            "--par-threshold", str(args.par_threshold), "--reps", str(args.reps),
            "--seed", str(args.seed),
        ]
        print("$ " + " ".join(command), flush=True)
        subprocess.run(command, cwd=ROOT, check=True)
        with open(os.path.join(run_dir, "latency.csv"), newline="") as source:
            latencies = csv.DictReader(source)
            proposed = [row for row in latencies if row["method"].startswith("PROPOSED: ")]
        if not proposed:
            raise RuntimeError(f"no pooled proposed-index measurements in {run_dir}/latency.csv")
        for row in proposed:
            rows.append({
                "threads": threads,
                "design_p": design_p,
                "query_set": row["query_set"],
                "n_queries": row["n_queries"],
                "mean_us": row["mean_us"],
                "p50_us": row["p50_us"],
                "p95_us": row["p95_us"],
            })

    if os.path.dirname(output):
        os.makedirs(os.path.dirname(output), exist_ok=True)
    with open(output, "w", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=[
            "threads", "design_p", "query_set", "n_queries", "mean_us", "p50_us", "p95_us",
        ])
        writer.writeheader()
        writer.writerows(rows)
    print(f"Measured scaling written to {output}")


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as error:
        sys.exit(error.returncode)
