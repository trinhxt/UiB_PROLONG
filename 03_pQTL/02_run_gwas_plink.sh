#!/usr/bin/env bash
# ==============================================================================
# 03_pQTL/02_run_gwas_plink.sh
#
# Manuscript Section:
#   Protein Quantitative Trait Loci analysis — Genome-Wide Association Analysis
#
# Purpose:
#   Run genome-wide linear regression across autosomes 1–22 on imputed dosages
#   (HRC r1.1 2016 EUR reference panel, INFO > 0.4) enforcing standard GWAS QC:
#     - Minor allele frequency (MAF) > 0.05
#     - Individual missingness (--mind) < 0.05
#     - Genotype missingness (--geno) < 0.01
#     - Hardy-Weinberg equilibrium P > 1e-6
#     - Covariates: sex, age at visit, study site (source), complication status
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../config/config.sh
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
    echo "Warning: Imputed VCF missing for chr${chr} ($vcf_file). Skipping." >&2
    return
  fi
  if [[ ! -f "$PHENO_FILE" || ! -f "$COVAR_FILE" ]]; then
    echo "ERROR: Missing phenotype ($PHENO_FILE) or covariate ($COVAR_FILE) file." >&2
    exit 1
  fi

  local pheno_to_run
  pheno_to_run="$(create_remaining_pheno "$PHENO_FILE" "Abundance" "$chr")"
  if [[ "$pheno_to_run" == "SKIP" ]]; then
    echo "Chr ${chr}: all protein GWAS outputs present. Skipping."
    return
  fi

  echo "Running pQTL GWAS on chromosome ${chr}..."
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
echo "Completed genome-wide pQTL association scans in: $OUT_ASSOC"
