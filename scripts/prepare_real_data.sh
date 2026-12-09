#!/usr/bin/env bash
# Reproducible sample -> AF -> SnpEff -> ClinVar -> flattened VCF pipeline.
# Usage: CLINVAR_VCF=/path/clinvar.vcf.gz SNPEFF_DB=GRCh38.p14 \
#        SNPEFF_JAR=/path/snpEff.jar SNPEFF_CONFIG=/path/snpEff.config \
#        bash scripts/prepare_real_data.sh [input.vcf[.gz]] [output-dir]
set -euo pipefail
cd "$(dirname "$0")/.."

INPUT=${1:-data/raw/CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.filtered.shapeit2-duohmm-phased.vcf}
OUT_DIR=${2:-data/real}
SAMPLE_COUNT=${SAMPLE_COUNT:-50}
SAMPLE_SEED=${SAMPLE_SEED:-42}
CLINVAR_VCF=${CLINVAR_VCF:?Set CLINVAR_VCF to an indexed ClinVar VCF matching the input genome build}
SNPEFF_DB=${SNPEFF_DB:?Set SNPEFF_DB to the SnpEff database matching the input genome build}
SNPEFF_JAR=${SNPEFF_JAR:-}
SNPEFF_CONFIG=${SNPEFF_CONFIG:-}
CLINVAR_CHROM_MAP=${CLINVAR_CHROM_MAP:-}
CLINVAR_RELEASE=${CLINVAR_RELEASE:-unspecified}

for tool in bcftools bgzip java python3; do
  command -v "$tool" >/dev/null 2>&1 || { echo "Required tool not found: $tool" >&2; exit 1; }
done
if [[ -z "$SNPEFF_JAR" ]]; then
  command -v snpEff >/dev/null 2>&1 || { echo "Set SNPEFF_JAR or install snpEff on PATH" >&2; exit 1; }
elif [[ ! -f "$SNPEFF_JAR" ]]; then
  echo "SnpEff JAR not found: $SNPEFF_JAR" >&2
  exit 1
fi
if [[ -n "$SNPEFF_CONFIG" && ! -f "$SNPEFF_CONFIG" ]]; then
  echo "SnpEff config not found: $SNPEFF_CONFIG" >&2
  exit 1
fi
if [[ -n "$CLINVAR_CHROM_MAP" && ! -f "$CLINVAR_CHROM_MAP" ]]; then
  echo "ClinVar chromosome map not found: $CLINVAR_CHROM_MAP" >&2
  exit 1
fi
[[ -f "$INPUT" ]] || { echo "Input VCF not found: $INPUT" >&2; exit 1; }
[[ -f "$CLINVAR_VCF" ]] || { echo "ClinVar VCF not found: $CLINVAR_VCF" >&2; exit 1; }
[[ -f "${CLINVAR_VCF}.tbi" || -f "${CLINVAR_VCF}.csi" ]] || {
  echo "ClinVar VCF must have a .tbi or .csi index: $CLINVAR_VCF" >&2; exit 1;
}
[[ "$SAMPLE_COUNT" =~ ^[1-9][0-9]*$ ]] || { echo "SAMPLE_COUNT must be a positive integer" >&2; exit 1; }
[[ "$SAMPLE_SEED" =~ ^[0-9]+$ ]] || { echo "SAMPLE_SEED must be a non-negative integer" >&2; exit 1; }

mkdir -p "$OUT_DIR"
OUT_DIR=$(cd "$OUT_DIR" && pwd)
WORK=$(mktemp -d "$OUT_DIR/.prepare.XXXXXX")
trap 'rm -rf "$WORK"' EXIT

bcftools query -l "$INPUT" > "$WORK/all_samples.txt"
python3 -c '
import random, sys
samples = [line.rstrip("\n") for line in open(sys.argv[1]) if line.strip()]
count, seed = int(sys.argv[2]), int(sys.argv[3])
if len(samples) < count:
    raise SystemExit(f"Input has {len(samples)} samples; {count} requested")
selected = sorted(random.Random(seed).sample(samples, count))
with open(sys.argv[4], "w") as out:
    out.write("\n".join(selected) + "\n")
' "$WORK/all_samples.txt" "$SAMPLE_COUNT" "$SAMPLE_SEED" "$WORK/samples.txt"

echo "Selecting $SAMPLE_COUNT samples (seed=$SAMPLE_SEED), then calculating cohort AF"
bcftools view -S "$WORK/samples.txt" -Ou "$INPUT" \
  | bcftools +fill-tags -Ou -- -t AF \
  | bcftools view -Oz -o "$WORK/cohort_af.vcf.gz"

echo "Annotating with SnpEff database $SNPEFF_DB"
if [[ -n "$SNPEFF_JAR" ]]; then
  if [[ -n "$SNPEFF_CONFIG" ]]; then
    java -jar "$SNPEFF_JAR" -c "$SNPEFF_CONFIG" -noStats "$SNPEFF_DB" "$WORK/cohort_af.vcf.gz" \
      | bgzip -c > "$WORK/snpeff.vcf.gz"
  else
    java -jar "$SNPEFF_JAR" -noStats "$SNPEFF_DB" "$WORK/cohort_af.vcf.gz" \
      | bgzip -c > "$WORK/snpeff.vcf.gz"
  fi
else
  if [[ -n "$SNPEFF_CONFIG" ]]; then
    snpEff -c "$SNPEFF_CONFIG" -noStats "$SNPEFF_DB" "$WORK/cohort_af.vcf.gz" \
      | bgzip -c > "$WORK/snpeff.vcf.gz"
  else
    snpEff -noStats "$SNPEFF_DB" "$WORK/cohort_af.vcf.gz" \
      | bgzip -c > "$WORK/snpeff.vcf.gz"
  fi
fi

echo "Adding ClinVar significance annotations"
CLINVAR_ANNOTATION_VCF=$CLINVAR_VCF
if [[ -n "$CLINVAR_CHROM_MAP" ]]; then
  bcftools annotate --rename-chrs "$CLINVAR_CHROM_MAP" -Oz \
    -o "$WORK/clinvar_renamed.vcf.gz" "$CLINVAR_VCF"
  bcftools index -t "$WORK/clinvar_renamed.vcf.gz"
  CLINVAR_ANNOTATION_VCF="$WORK/clinvar_renamed.vcf.gz"
fi
bcftools annotate -a "$CLINVAR_ANNOTATION_VCF" \
  -c CHROM,POS,REF,ALT,INFO/CLNSIG -Oz \
  -o "$WORK/annotated.vcf.gz" "$WORK/snpeff.vcf.gz"
bcftools index -t "$WORK/annotated.vcf.gz"

echo "Flattening carrier genotypes and per-ALT annotations"
python3 scripts/flatten_vcf.py "$WORK/annotated.vcf.gz" > "$WORK/real_flat.vcf"
cp "$WORK/samples.txt" "$WORK/selected_samples.txt"
if [[ -n "$SNPEFF_JAR" ]]; then
  SNPEFF_VERSION=$(java -jar "$SNPEFF_JAR" -version 2>&1 | head -n 1)
else
  SNPEFF_VERSION=$(snpEff -version 2>&1 | head -n 1)
fi
{
  printf 'input=%s\nclinvar=%s\nclinvar_release=%s\nsnpeff_database=%s\nsnpeff_version=%s\nsample_count=%s\nsample_seed=%s\n' \
    "$INPUT" "$CLINVAR_VCF" "$CLINVAR_RELEASE" "$SNPEFF_DB" "$SNPEFF_VERSION" \
    "$SAMPLE_COUNT" "$SAMPLE_SEED"
  if [[ -n "$CLINVAR_CHROM_MAP" ]]; then
    printf 'clinvar_chromosome_map=%s\n' "$CLINVAR_CHROM_MAP"
  fi
  bcftools --version > "$WORK/bcftools_version.txt"
  IFS= read -r version < "$WORK/bcftools_version.txt"
  printf '%s\n' "$version"
} > "$WORK/metadata.txt"
mv "$WORK/real_flat.vcf" "$OUT_DIR/real_flat.vcf"
mv "$WORK/selected_samples.txt" "$OUT_DIR/selected_samples.txt"
mv "$WORK/metadata.txt" "$OUT_DIR/metadata.txt"
echo "Prepared $OUT_DIR/real_flat.vcf"
