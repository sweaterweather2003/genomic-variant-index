#!/usr/bin/env python3
"""Create a deterministic, patient-stratified sample from a flattened VCF."""
import argparse
import random
import sys
from collections import Counter


def _allocate_quotas(counts, limit):
    patients = sorted(counts)
    target = min(limit, sum(counts.values()))
    base, remainder = divmod(target, len(patients))
    quotas = {
        patient: min(counts[patient], base + (index < remainder))
        for index, patient in enumerate(patients)
    }

    remaining = target - sum(quotas.values())
    while remaining:
        progress = False
        for patient in patients:
            if quotas[patient] < counts[patient]:
                quotas[patient] += 1
                remaining -= 1
                progress = True
                if not remaining:
                    break
        if not progress:
            raise RuntimeError("Could not allocate all sampled rows")
    return quotas, target


def sample_flat_vcf(source_path, target_path, limit=50000, seed=42, summary_path=None):
    counts = Counter()
    headers = []
    has_column_header = False
    with open(source_path, encoding="utf-8") as source:
        for line_number, line in enumerate(source, 1):
            if line.startswith("#"):
                headers.append(line)
                has_column_header = has_column_header or line.startswith("#CHROM\t")
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{source_path}:{line_number}: expected 9 VCF columns")
            counts[fields[8]] += 1

    if not has_column_header:
        raise ValueError(f"{source_path}: missing #CHROM header")
    if not counts:
        raise ValueError(f"{source_path}: contains no data rows")

    quotas, target = _allocate_quotas(counts, limit)
    reservoirs = {patient: [] for patient, quota in quotas.items() if quota}
    seen = Counter()
    rng = random.Random(seed)
    row_number = 0
    with open(source_path, encoding="utf-8") as source:
        for line in source:
            if line.startswith("#"):
                continue
            row_number += 1
            patient = line.rstrip("\r\n").split("\t")[8]
            quota = quotas[patient]
            if not quota:
                continue
            seen[patient] += 1
            reservoir = reservoirs[patient]
            item = (row_number, line)
            if len(reservoir) < quota:
                reservoir.append(item)
            else:
                index = rng.randrange(seen[patient])
                if index < quota:
                    reservoir[index] = item

    selected = sorted(
        (item for reservoir in reservoirs.values() for item in reservoir),
        key=lambda item: item[0],
    )
    if len(selected) != target:
        raise RuntimeError(f"Sampled {len(selected)} rows; expected {target}")

    with open(target_path, "w", encoding="utf-8", newline="") as target_file:
        for header in headers:
            if header.startswith("#CHROM\t"):
                target_file.write("##demo_subset_method=per_patient_reservoir\n")
                target_file.write(f"##demo_subset_limit={limit}\n")
                target_file.write(f"##demo_subset_seed={seed}\n")
            target_file.write(header)
        for _, line in selected:
            target_file.write(line)

    if summary_path:
        with open(summary_path, "w", encoding="utf-8") as summary:
            summary.write("dataset=1000_genomes_chr22\n")
            summary.write(f"source_rows={sum(counts.values())}\n")
            summary.write(f"source_patients={len(counts)}\n")
            summary.write(f"sampled_rows={target}\n")
            summary.write(f"sampled_patients={len(reservoirs)}\n")
            summary.write(f"row_limit={limit}\n")
            summary.write(f"sampling=per_patient_reservoir\nseed={seed}\n")

    return target, len(reservoirs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="flattened VCF to sample")
    parser.add_argument("output", help="sampled flattened VCF destination")
    parser.add_argument("--max-rows", type=int, default=50000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--summary", help="optional key-value summary output")
    args = parser.parse_args()
    if args.max_rows < 1:
        parser.error("--max-rows must be positive")
    if args.seed < 0:
        parser.error("--seed must be non-negative")

    rows, patients = sample_flat_vcf(
        args.input, args.output, args.max_rows, args.seed, args.summary
    )
    print(f"Wrote {rows:,} sampled rows from {patients:,} patients to {args.output}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError) as error:
        print(f"Error: {error}", file=sys.stderr)
        sys.exit(1)
