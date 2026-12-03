#!/usr/bin/env python3
"""Repeat benchmark processes and summarize run-level latency with 95% CIs."""
import argparse
import csv
import math
import os
import statistics
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T95 = {
    1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447,
    7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179,
    13: 2.160, 14: 2.145, 15: 2.131, 16: 2.120, 17: 2.110, 18: 2.101,
    19: 2.093, 20: 2.086, 21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064,
    25: 2.060, 26: 2.056, 27: 2.052, 28: 2.048, 29: 2.045, 30: 2.042,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bench", default=os.path.join("build", "bench"))
    parser.add_argument("--vcf", default=os.path.join("data", "variants.vcf"))
    parser.add_argument("--runs", type=int, default=10)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--bench-reps", type=int, default=3)
    parser.add_argument("--design-p", type=int, default=0)
    parser.add_argument("--k", type=int, default=4)
    parser.add_argument("--par-threshold", type=int, default=8192)
    parser.add_argument("--out-dir", default=os.path.join("results", "repeated_runs"))
    parser.add_argument("--summary", default=os.path.join("results", "repeated_summary.csv"))
    args = parser.parse_args()
    if args.runs < 2:
        parser.error("--runs must be at least 2 to calculate a confidence interval")
    if args.threads < 1 or args.bench_reps < 1:
        parser.error("--threads and --bench-reps must be positive")

    bench = args.bench if os.path.isabs(args.bench) else os.path.join(ROOT, args.bench)
    vcf = args.vcf if os.path.isabs(args.vcf) else os.path.join(ROOT, args.vcf)
    out_dir = args.out_dir if os.path.isabs(args.out_dir) else os.path.join(ROOT, args.out_dir)
    summary = args.summary if os.path.isabs(args.summary) else os.path.join(ROOT, args.summary)
    if not os.path.isfile(bench):
        parser.error(f"benchmark executable not found: {bench}")
    if not os.path.isfile(vcf):
        parser.error(f"VCF not found: {vcf}")

    raw = []
    for run in range(1, args.runs + 1):
        run_dir = os.path.join(out_dir, f"run-{run:03d}")
        os.makedirs(run_dir, exist_ok=True)
        command = [
            bench, "--vcf", vcf, "--out", run_dir, "--threads", str(args.threads),
            "--k", str(args.k), "--par-threshold", str(args.par_threshold),
            "--reps", str(args.bench_reps), "--seed", str(args.seed),
        ]
        if args.design_p:
            command.extend(["--design-p", str(args.design_p)])
        print(f"Run {run}/{args.runs}: " + " ".join(command), flush=True)
        subprocess.run(command, cwd=ROOT, check=True)
        with open(os.path.join(run_dir, "latency.csv"), newline="") as source:
            for row in csv.DictReader(source):
                raw.append({
                    "run": run,
                    "seed": args.seed,
                    "query_set": row["query_set"],
                    "method": row["method"],
                    "mean_us": float(row["mean_us"]),
                })

    raw_path = os.path.join(out_dir, "repeated_latency.csv")
    with open(raw_path, "w", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=["run", "seed", "query_set", "method", "mean_us"])
        writer.writeheader()
        writer.writerows(raw)

    groups = {}
    for row in raw:
        groups.setdefault((row["query_set"], row["method"]), []).append(row["mean_us"])
    if os.path.dirname(summary):
        os.makedirs(os.path.dirname(summary), exist_ok=True)
    with open(summary, "w", newline="") as target:
        fields = ["query_set", "method", "runs", "mean_us", "ci95_halfwidth_us", "mean_plus_minus_ci95_us"]
        writer = csv.DictWriter(target, fieldnames=fields)
        writer.writeheader()
        for (query_set, method), values in sorted(groups.items()):
            mean = statistics.mean(values)
            halfwidth = (T95.get(len(values) - 1, 1.96) * statistics.stdev(values)
                         / math.sqrt(len(values)))
            writer.writerow({
                "query_set": query_set,
                "method": method,
                "runs": len(values),
                "mean_us": f"{mean:.4f}",
                "ci95_halfwidth_us": f"{halfwidth:.4f}",
                "mean_plus_minus_ci95_us": f"{mean:.4f} +/- {halfwidth:.4f}",
            })
    print(f"Run-level latency: {raw_path}")
    print(f"Mean +/- 95% Student-t interval: {summary}")


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as error:
        sys.exit(error.returncode)
