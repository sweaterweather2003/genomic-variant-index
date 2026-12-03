#!/usr/bin/env python3
"""Flatten an annotated multi-sample VCF to patient x ALT-allele observations.

The output contains one row for each sample carrying each non-reference ALT
allele. ANN annotations are matched to that ALT; intergenic annotations are
never treated as genes. When several gene annotations match, the most severe
consequence is retained because the index data model stores one gene per row.
"""
import argparse
import gzip
import sys

CONS = ["synonymous_variant", "missense_variant", "intron_variant",
        "splice_region_variant", "stop_gained", "frameshift_variant",
        "3_prime_UTR_variant", "other"]
SO2CLASS = {
    "synonymous_variant": 0,
    "missense_variant": 1,
    "intron_variant": 2,
    "splice_region_variant": 3,
    "splice_donor_variant": 3,
    "splice_acceptor_variant": 3,
    "stop_gained": 4,
    "frameshift_variant": 5,
    "3_prime_UTR_variant": 6,
}
CONS_PRIORITY = {4: 0, 5: 0, 3: 1, 1: 2, 2: 3, 0: 4, 6: 5, 7: 6}
CLN = {
    "benign": ("Benign", 0),
    "likely_benign": ("Likely_benign", 1),
    "benign/likely_benign": ("Likely_benign", 1),
    "uncertain_significance": ("Uncertain_significance", 2),
    "likely_pathogenic": ("Likely_pathogenic", 3),
    "pathogenic/likely_pathogenic": ("Pathogenic", 4),
    "pathogenic": ("Pathogenic", 4),
    "1": ("Benign", 0),
    "2": ("Likely_benign", 1),
    "3": ("Uncertain_significance", 2),
    "4": ("Likely_pathogenic", 3),
    "5": ("Pathogenic", 4),
}


def parse_info(info):
    fields = {}
    for item in info.split(";"):
        key, sep, value = item.partition("=")
        if sep:
            fields[key] = value
    return fields


def _annotation_class(terms):
    classes = [SO2CLASS.get(term, 7) for term in terms.split("&")
               if term not in ("", "intergenic_region")]
    return min(classes, key=lambda c: CONS_PRIORITY[c]) if classes else None


def _select_annotation(info, alt, ref, alt_count):
    fields = parse_info(info)
    raw_annotations = fields.get("ANN", "")
    annotations = raw_annotations.split(",") if raw_annotations not in ("", ".") else []
    candidates = []
    for annotation in annotations:
        parts = annotation.split("|")
        if len(parts) < 6:
            continue
        allele, terms, gene_name, gene_id, feature_type = (
            parts[0], parts[1], parts[3], parts[4], parts[5]
        )
        if feature_type.lower() == "intergenic_region" or "intergenic_region" in terms:
            continue
        if allele != alt and not (allele == "-" and len(ref) > len(alt)):
            continue
        gene = gene_name or gene_id
        consequence = _annotation_class(terms)
        if gene and gene not in (".", "-") and consequence is not None:
            candidates.append((CONS_PRIORITY[consequence], gene, consequence))

    if not candidates and alt_count == 1 and not annotations:
        gene = fields.get("GENE", "")
        consequence = _annotation_class(fields.get("CSQ", "other"))
        if gene and gene not in (".", "-") and consequence is not None:
            candidates.append((CONS_PRIORITY[consequence], gene, consequence))
    if not candidates:
        return "", 7
    _, gene, consequence = min(candidates)
    return gene, consequence


def _clinvar(value):
    tokens = [token.strip().lower().replace(" ", "_")
              for token in value.replace("|", ",").split(",") if token.strip()]
    choices = [CLN.get(token, ("Uncertain_significance", 2)) for token in tokens]
    return max(choices, key=lambda choice: choice[1])[0] if choices else "Uncertain_significance"


def _allele_frequency(value, allele_index):
    values = value.split(",") if value else []
    if not values:
        return 0.0
    selected = values[allele_index - 1] if len(values) >= allele_index else values[0]
    try:
        frequency = float(selected)
    except ValueError:
        return 0.0
    return frequency if 0.0 <= frequency <= 1.0 else 0.0


def _open_vcf(path):
    return gzip.open(path, "rt") if path.lower().endswith(".gz") else open(path, "rt")


def flatten(src, out):
    with _open_vcf(src) as fh:
        samples = []
        out.write("##fileformat=VCFv4.2\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tSAMPLE\n")
        for line_number, line in enumerate(fh, 1):
            if line.startswith("##"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] == "#CHROM":
                if len(fields) < 10:
                    raise ValueError(f"{src}:{line_number}: expected sample columns")
                samples = fields[9:]
                continue
            if line.startswith("#"):
                continue
            if len(fields) < 10 or not samples:
                raise ValueError(f"{src}:{line_number}: expected a VCF with sample genotypes")
            if len(fields) != 9 + len(samples):
                raise ValueError(f"{src}:{line_number}: sample column count does not match the VCF header")
            chrom, pos, ident, ref, alt_text, qual, filt, info, fmt = fields[:9]
            alts = alt_text.split(",")
            format_keys = fmt.split(":")
            if "GT" not in format_keys:
                raise ValueError(f"{src}:{line_number}: FORMAT has no GT field")
            gt_index = format_keys.index("GT")
            info_fields = parse_info(info)
            per_allele = {}
            for allele_index, alt in enumerate(alts, 1):
                gene, consequence = _select_annotation(info, alt, ref, len(alts))
                if gene:
                    per_allele[allele_index] = (
                        gene, CONS[consequence], _clinvar(info_fields.get("CLNSIG", "")),
                        _allele_frequency(info_fields.get("AF", ""), allele_index),
                    )

            for sample, cell in zip(samples, fields[9:]):
                values = cell.split(":")
                if gt_index >= len(values):
                    raise ValueError(f"{src}:{line_number}: sample {sample} has no GT value")
                alleles = set(values[gt_index].replace("|", "/").split("/"))
                for allele in sorted((a for a in alleles if a not in ("0", ".")), key=int):
                    index = int(allele)
                    if index < 1 or index > len(alts):
                        raise ValueError(f"{src}:{line_number}: genotype allele {index} is out of range")
                    annotation = per_allele.get(index)
                    if annotation is None:
                        continue
                    gene, consequence, significance, frequency = annotation
                    single_alt = alts[index - 1]
                    flat_info = (f"GENE={gene};CSQ={consequence};CLNSIG={significance};"
                                 f"AF={frequency:.6f}")
                    out.write(f"{chrom}\t{pos}\t{ident}\t{ref}\t{single_alt}\t{qual}\t"
                              f"{filt}\t{flat_info}\t{sample}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vcf", help="annotated multi-sample VCF or VCF.GZ")
    args = parser.parse_args()
    flatten(args.vcf, sys.stdout)


if __name__ == "__main__":
    main()
