#!/usr/bin/env python3
"""Measure OS-reported peak RSS in an isolated process for every index method."""
import argparse
import csv
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
METHODS = ["full_scan", "bptree", "clustered_bptree", "lsm", "bitmap", "hash", "proposed"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--probe", default=os.path.join("build", "memory_bench"))
    parser.add_argument("--vcf", default=os.path.join("data", "variants.vcf"))
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--design-p", type=int, default=0)
    parser.add_argument("--k", type=int, default=4)
    parser.add_argument("--par-threshold", type=int, default=8192)
    parser.add_argument("--output", default=os.path.join("results", "memory.csv"))
    args = parser.parse_args()
    if args.threads < 1 or args.k < 1:
        parser.error("--threads and --k must be positive")

    probe = args.probe if os.path.isabs(args.probe) else os.path.join(ROOT, args.probe)
    vcf = args.vcf if os.path.isabs(args.vcf) else os.path.join(ROOT, args.vcf)
    output = args.output if os.path.isabs(args.output) else os.path.join(ROOT, args.output)
    if not os.path.isfile(probe):
        parser.error(f"memory probe executable not found: {probe}")
    if not os.path.isfile(vcf):
        parser.error(f"VCF not found: {vcf}")

    rows = []
    for method in METHODS:
        command = [
            probe, "--vcf", vcf, "--method", method, "--threads", str(args.threads),
            "--k", str(args.k), "--par-threshold", str(args.par_threshold),
        ]
        if args.design_p:
            command.extend(["--design-p", str(args.design_p)])
        print(f"Measuring {method} in an isolated process", flush=True)
        result = subprocess.run(command, cwd=ROOT, text=True, capture_output=True)
        if result.returncode:
            sys.stderr.write(result.stderr)
            raise subprocess.CalledProcessError(result.returncode, command)
        parsed = list(csv.DictReader(result.stdout.splitlines()))
        if len(parsed) != 1:
            raise RuntimeError(f"memory probe returned unexpected output for {method}: {result.stdout}")
        row = parsed[0]
        rows.append({
            "method": row["method"],
            "rows": row["rows"],
            "build_ms": row["build_ms"],
            "index_mb": row["index_mb"],
            "clustered_data_copy_mb": row["clustered_data_copy_mb"],
            "peak_rss_mb": row["peak_rss_mb"],
        })

    parent = os.path.dirname(output)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(output, "w", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=[
            "method", "rows", "build_ms", "index_mb",
            "clustered_data_copy_mb", "peak_rss_mb",
        ])
        writer.writeheader()
        writer.writerows(rows)
    print(f"OS-measured peak RSS written to {output}")


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as error:
        sys.exit(error.returncode)
