#!/usr/bin/env bash
# ==============================================================================
# 03_pQTL/00_filter_imputation_info.sh
#
# Manuscript Section:
#   Protein Quantitative Trait Loci analysis — Genome-Wide Association Analysis
#
# Purpose:
#   Post-imputation quality filter retaining variants imputed on the Michigan
#   Imputation Server (HRC r1.1 2016 EUR reference panel) with imputation
#   quality R2 / INFO > 0.4 and PASS filter status.
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../config/config.sh
source "$SCRIPT_DIR/../config/config.sh"

mkdir -p "$GENO_QC_VCF_DIR"

shopt -s nullglob
vcf_files=( "$GENO_RAW_VCF_DIR"/chr*.dose.vcf.gz )
shopt -u nullglob

if [[ ${#vcf_files[@]} -eq 0 ]]; then
  echo "ERROR: No imputed chr*.dose.vcf.gz files found in $GENO_RAW_VCF_DIR" >&2
  exit 1
fi

for vcf in "${vcf_files[@]}"; do
  base="$(basename "$vcf")"
  out="$GENO_QC_VCF_DIR/$base"
  echo "Filtering imputation quality (INFO/R2 > 0.4): $base"
  "$BCFTOOLS_BIN" view \
    -i 'INFO/R2>0.4' \
    -f PASS,. \
    -Oz -o "$out" "$vcf"
  "$BCFTOOLS_BIN" index -t "$out"
done

echo "Completed post-imputation R2 > 0.4 filtering in: $GENO_QC_VCF_DIR"
