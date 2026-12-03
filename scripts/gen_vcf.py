#!/usr/bin/env python3
"""
Synthetic *flattened cohort VCF* generator with realistic skew.

Each output line is one (patient, variant) observation:

  #CHROM POS ID REF ALT QUAL FILTER INFO                                  SAMPLE
  chr17  43094000 . A  G  50   PASS  GENE=BRCA1;CSQ=missense_variant;
                                     CLNSIG=Pathogenic;AF=0.0004          P000042

Properties that matter for the index research question
  * Gene popularity follows a Zipf law (--zipf-s) -> a few "mega genes" own a
    large share of all variants (the skew problem).
  * Variants are *recurrent sites*: many patients share the same site.
  * Positions inside a gene are clustered around mutation hotspots.
  * Rows are written patient-major (one coordinate-sorted VCF block per
    patient, concatenated) -- exactly how a cohort database ingests data.
  * Consequence / clinical significance / allele-frequency are correlated
    (loss-of-function variants are more often pathogenic and rarer).

Gene names for the first ranks are real gene symbols and use the correct
chromosome, but *coordinates and counts are synthetic* (this is a benchmark
generator, not an annotation resource).  To use real data see README.md
("Using real VCFs").
"""
import argparse
import numpy as np
import pandas as pd

CONS = ["synonymous_variant", "missense_variant", "intron_variant",
        "splice_region_variant", "stop_gained", "frameshift_variant",
        "3_prime_UTR_variant", "other"]
CONS_P = np.array([.20, .35, .25, .05, .03, .04, .06, .02])
CLN = ["Benign", "Likely_benign", "Uncertain_significance",
       "Likely_pathogenic", "Pathogenic"]

# approximate GRCh38 chromosome lengths
CHROM_LEN = {1: 248956422, 2: 242193529, 3: 198295559, 4: 190214555,
             5: 181538259, 6: 170805979, 7: 159345973, 8: 145138636,
             9: 138394717, 10: 133797422, 11: 135086622, 12: 133275309,
             13: 114364328, 14: 107043718, 15: 101991189, 16: 90338345,
             17: 83257441, 18: 80373285, 19: 58617616, 20: 64444167,
             21: 46709983, 22: 50818468, 23: 156040895}  # 23 == X

# (symbol, chromosome) in popularity-rank order (synthetic ranking)
REAL_GENES = [("TTN", 2), ("MUC16", 19), ("BRCA2", 13), ("APOB", 2),
              ("RYR2", 1), ("NF1", 17), ("BRCA1", 17), ("TP53", 17),
              ("CFTR", 7), ("APC", 5), ("DMD", 23), ("ATM", 11),
              ("FBN1", 15), ("PKD1", 16), ("MYH7", 14), ("SCN5A", 3),
              ("LDLR", 19), ("RYR1", 19), ("EGFR", 7), ("KRAS", 12),
              ("PTEN", 10), ("MLH1", 3), ("MSH2", 2), ("PALB2", 16),
              ("CHEK2", 22), ("RB1", 13), ("VHL", 3), ("PKD2", 4),
              ("HBB", 11), ("MUC4", 3)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", type=int, default=1_000_000)
    ap.add_argument("--patients", type=int, default=2000)
    ap.add_argument("--genes", type=int, default=2000)
    ap.add_argument("--zipf-s", type=float, default=1.0,
                    help="Zipf exponent for gene popularity (0 = uniform)")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="data/variants.vcf")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    G, N = a.genes, a.rows
    assert N < (1 << 22), "row ids are packed in 22 bits (max 4,194,303 rows)"
    assert G < (1 << 14), "gene ids are packed in 14 bits"

    # ---------------- gene table ----------------
    names = [g for g, _ in REAL_GENES][:G]
    chroms = [c for _, c in REAL_GENES][:G]
    chr_ids = np.array(list(CHROM_LEN))
    chr_w = np.array([CHROM_LEN[c] for c in chr_ids], float)
    chr_w /= chr_w.sum()
    for i in range(len(names), G):
        names.append(f"GENE{i + 1:05d}")
        chroms.append(int(rng.choice(chr_ids, p=chr_w)))
    chroms = np.array(chroms)

    ranks = np.arange(1, G + 1, dtype=float)
    w = ranks ** (-a.zipf_s)
    w /= w.sum()
    gene_rows = rng.multinomial(N, w)               # skewed variant count / gene
    span = (20_000 + 3_000_000 * w).astype(np.int64)
    start = np.array([rng.integers(1_000_000, CHROM_LEN[c] - s - 1_000_000)
                      for c, s in zip(chroms, span)])

    # ---------------- recurrent sites per gene ----------------
    n_sites = np.maximum(1, gene_rows // 4)
    site_off = np.concatenate([[0], np.cumsum(n_sites)[:-1]])
    S = int(n_sites.sum())
    site_gene = np.repeat(np.arange(G), n_sites)
    pos = np.empty(S, dtype=np.int64)
    for g in range(G):
        n, o = n_sites[g], site_off[g]
        hot = start[g] + rng.integers(0, span[g], size=5)
        use_hot = rng.random(n) < 0.5
        centre = hot[rng.integers(0, 5, size=n)]
        p = np.where(use_hot, rng.normal(centre, span[g] * 0.02),
                     start[g] + rng.integers(0, span[g], size=n))
        pos[o:o + n] = np.clip(p, start[g], start[g] + span[g]).astype(np.int64)

    cons = rng.choice(len(CONS), size=S, p=CONS_P / CONS_P.sum())
    lof = (cons == 4) | (cons == 5)
    mis = cons == 1
    cln_p = np.empty((S, 5))
    cln_p[:] = [.49, .30, .20, .007, .003]
    cln_p[mis] = [.15, .17, .55, .08, .05]
    cln_p[lof] = [.05, .05, .35, .20, .35]
    cum = cln_p.cumsum(axis=1)
    cln = (rng.random((S, 1)) > cum).sum(axis=1).clip(0, 4)
    patho = cln >= 3
    af = 10 ** np.where(patho, rng.uniform(-5, -2.5, S), rng.uniform(-5, -0.3, S))
    bases = np.array(list("ACGT"))
    ref_i = rng.integers(0, 4, S)
    alt_i = (ref_i + rng.integers(1, 4, S)) % 4
    ref = bases[ref_i]
    alt = bases[alt_i]
    fs = cons == 5
    alt = np.where(fs, np.char.add(ref, bases[rng.integers(0, 4, S)]), alt)

    # ---------------- observations (rows) ----------------
    row_gene = np.repeat(np.arange(G), gene_rows)
    row_site = site_off[row_gene] + (rng.random(N) * n_sites[row_gene]).astype(np.int64)
    pw = rng.lognormal(0, 0.6, a.patients)
    pw /= pw.sum()
    row_pat = rng.choice(a.patients, size=N, p=pw)
    # patient-major, coordinate-sorted inside each patient
    order = np.lexsort((pos[row_site], chroms[row_gene], row_pat))
    row_gene, row_site, row_pat = row_gene[order], row_site[order], row_pat[order]

    gname = np.array(names)[row_gene]
    info = ("GENE=" + pd.Series(gname) +
            ";CSQ=" + pd.Series(np.array(CONS)[cons[row_site]]) +
            ";CLNSIG=" + pd.Series(np.array(CLN)[cln[row_site]]) +
            ";AF=" + pd.Series(np.char.mod("%.6f", af[row_site])))
    df = pd.DataFrame({
        "c": "chr" + pd.Series(np.where(chroms[row_gene] == 23, "X",
                                        chroms[row_gene].astype(str))),
        "p": pos[row_site], "i": ".", "r": ref[row_site], "a": alt[row_site],
        "q": 50, "f": "PASS", "info": info,
        "s": "P" + pd.Series(row_pat).astype(str).str.zfill(6)})
    with open(a.out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("##source=gen_vcf.py synthetic flattened cohort\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tSAMPLE\n")
        df.to_csv(fh, sep="\t", header=False, index=False)
    top = np.argsort(-gene_rows)[:5]
    print(f"wrote {N:,} rows, {a.patients} patients, {G} genes -> {a.out}")
    print("top genes:", ", ".join(f"{names[g]}={gene_rows[g]:,} "
                                  f"({100 * gene_rows[g] / N:.1f}%)" for g in top))


if __name__ == "__main__":
    main()

