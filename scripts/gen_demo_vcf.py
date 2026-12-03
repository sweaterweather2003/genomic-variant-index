#!/usr/bin/env python3
"""Generate a small, dependency-free synthetic cohort for the web demo."""
import argparse
import random

CONSEQUENCES = [
    "synonymous_variant", "missense_variant", "intron_variant",
    "splice_region_variant", "stop_gained", "frameshift_variant",
    "3_prime_UTR_variant", "other",
]
SIGNIFICANCE = [
    "Benign", "Likely_benign", "Uncertain_significance",
    "Likely_pathogenic", "Pathogenic",
]
CHROMOSOMES = [1, 2, 3, 5, 7, 11, 13, 17, 19, 22]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", type=int, default=50000)
    parser.add_argument("--patients", type=int, default=500)
    parser.add_argument("--genes", type=int, default=256)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--out", default="data/demo.vcf")
    args = parser.parse_args()
    if args.rows < 1 or args.rows >= (1 << 22):
        parser.error("--rows must be between 1 and 4,194,303")
    if args.patients < 1 or args.genes < 1 or args.genes >= (1 << 14):
        parser.error("--patients must be positive and --genes must be between 1 and 16,383")

    random.seed(args.seed)
    genes = [f"GENE{i + 1:05d}" for i in range(args.genes)]
    with open(args.out, "w", encoding="utf-8") as output:
        output.write("##fileformat=VCFv4.2\n")
        output.write("##source=gen_demo_vcf.py synthetic demo data\n")
        output.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tSAMPLE\n")
        for row in range(args.rows):
            rank = random.paretovariate(1.0)
            gene_id = min(args.genes - 1, int(rank * args.genes / (rank + args.genes)))
            gene = genes[gene_id]
            chrom = CHROMOSOMES[gene_id % len(CHROMOSOMES)]
            pos = 1_000_000 + gene_id * 100_000 + random.randrange(100_000)
            cons = random.choices(CONSEQUENCES, weights=[20, 35, 25, 5, 3, 4, 6, 2])[0]
            clnsig = random.choices(SIGNIFICANCE, weights=[49, 30, 20, 0.7, 0.3])[0]
            af = 10 ** random.uniform(-5, -0.3)
            sample = f"P{random.randrange(args.patients):06d}"
            output.write(
                f"chr{chrom}\t{pos}\t.\tA\tG\t50\tPASS\t"
                f"GENE={gene};CSQ={cons};CLNSIG={clnsig};AF={af:.6f}\t{sample}\n"
            )
    print(f"Wrote {args.rows:,} synthetic rows for {args.patients} patients "
          f"and {args.genes} genes to {args.out}")


if __name__ == "__main__":
    main()
