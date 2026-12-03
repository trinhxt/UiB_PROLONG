#!/usr/bin/env bash
# Filter Michigan Imputation Server VCFs (HRC r1.1 2016 EUR) for INFO/R2 > 0.4.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config/config.sh"

mkdir -p "$GENO_QC_VCF_DIR"

shopt -s nullglob
vcf_files=( "$GENO_RAW_VCF_DIR"/chr*.dose.vcf.gz )
shopt -u nullglob

if [[ ${#vcf_files[@]} -eq 0 ]]; then
  echo "ERROR: No chr*.dose.vcf.gz files found in $GENO_RAW_VCF_DIR" >&2
  exit 1
fi

for vcf in "${vcf_files[@]}"; do
  base="$(basename "$vcf")"
  out="$GENO_QC_VCF_DIR/$base"
  echo "Filtering $base (INFO/R2 > 0.4)"
  "$BCFTOOLS_BIN" view \
    -i 'INFO/R2>0.4' \
    -f PASS,. \
    -Oz -o "$out" "$vcf"
  "$BCFTOOLS_BIN" index -t "$out"
done
