#!/usr/bin/env bash
# Autosomal dosage pQTL scans in PLINK 2.0 (chr1-22) with MAF, missingness, and HWE filters.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config/config.sh"

PHENO_DIR="$PQTL_OUT_DIR/pheno"
OUT_ASSOC="$PQTL_OUT_DIR/association"
LOCAL_TEMP="$PQTL_OUT_DIR/plink_tmp"
mkdir -p "$OUT_ASSOC" "$LOCAL_TEMP"

export TMPDIR="$LOCAL_TEMP"
export TEMP="$LOCAL_TEMP"
export TMP="$LOCAL_TEMP"

PHENO_FILE="$PHENO_DIR/pheno.txt"
COVAR_FILE="$PHENO_DIR/covariate.txt"

GENO_FILTERS=(--maf 0.05 --mind 0.05 --geno 0.01 --hwe 1e-6)

create_remaining_pheno() {
  local orig_pheno="$1"
  local tag="$2"
  local chr="$3"
  local out_prefix="$OUT_ASSOC/PROLONG_${tag}_chr${chr}"
  local temp_pheno="${orig_pheno}_remaining_chr${chr}.tmp"

  IFS=$'\t' read -r -a headers < "$orig_pheno"
  local keep_indices="1"
  local count=0

  for ((i = 1; i < ${#headers[@]}; i++)); do
    local prot="${headers[$i]}"
    if [[ ! -f "${out_prefix}.${prot}.glm.linear" ]]; then
      keep_indices="${keep_indices},$((i + 1))"
      count=$((count + 1))
    fi
  done

  if [[ "$count" -eq 0 ]]; then
    echo "SKIP"
  else
    cut -f "$keep_indices" "$orig_pheno" > "$temp_pheno"
    echo "$temp_pheno"
  fi
}

run_gwas_chr() {
  local chr="$1"
  local vcf_file="$GENO_QC_VCF_DIR/chr${chr}.dose.vcf.gz"

  if [[ ! -f "$vcf_file" ]]; then
    echo "Warning: VCF not found for chr${chr} ($vcf_file). Skipping." >&2
    return
  fi
  if [[ ! -f "$PHENO_FILE" || ! -f "$COVAR_FILE" ]]; then
    echo "ERROR: Missing phenotype or covariate file." >&2
    exit 1
  fi

  local pheno_to_run
  pheno_to_run="$(create_remaining_pheno "$PHENO_FILE" "Abundance" "$chr")"
  if [[ "$pheno_to_run" == "SKIP" ]]; then
    echo "Chr ${chr}: already completed."
    return
  fi

  echo "Running PLINK2 GLM for chr${chr}..."
  "$PLINK2_BIN" \
    --vcf "$vcf_file" dosage=DS \
    "${GENO_FILTERS[@]}" \
    --glm hide-covar omit-ref allow-no-covars \
    --no-input-missing-phenotype \
    --vif 100 \
    --pheno "$pheno_to_run" \
    --covar "$COVAR_FILE" \
    --memory "$MAX_MEM_MB" \
    --threads "$THREADS" \
    --out "$OUT_ASSOC/PROLONG_Abundance_chr${chr}"

  rm -f "$pheno_to_run"
}

for chr in {1..22}; do
  run_gwas_chr "$chr"
done

rm -rf "$LOCAL_TEMP"
