#!/usr/bin/env bash
# ==============================================================================
# config/config.sh
# Centralized, environment-configurable paths for shell-based genomics pipelines
# (PLINK v2.0 GWAS, PLINK v1.9 QC, bcftools imputation filtering, MAGMA v1.10)
#
# Override any variable in your shell environment prior to execution, e.g.:
#   export PROLONG_DATA_DIR="/secure/project/data"
#   export PROLONG_REF_DIR="/secure/project/ref"
#   export PROLONG_OUT_DIR="/secure/project/output"
#   export PLINK2_BIN="plink2"
#   export MAGMA_BIN="magma"
# ==============================================================================

SCRIPT_CONFIG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PROLONG_REPO_ROOT="${PROLONG_REPO_ROOT:-$(cd "$SCRIPT_CONFIG_DIR/.." && pwd)}"

# Core directories
export PROLONG_DATA_DIR="${PROLONG_DATA_DIR:-$PROLONG_REPO_ROOT/data}"
export PROLONG_REF_DIR="${PROLONG_REF_DIR:-$PROLONG_REPO_ROOT/ref}"
export PROLONG_OUT_DIR="${PROLONG_OUT_DIR:-$PROLONG_REPO_ROOT/output}"

# Module subdirectories
export GENO_RAW_VCF_DIR="${GENO_RAW_VCF_DIR:-$PROLONG_DATA_DIR/genotype_imputed_raw}"
export GENO_QC_VCF_DIR="${GENO_QC_VCF_DIR:-$PROLONG_DATA_DIR/genotype_imputed_R2_0.4}"
export PQTL_OUT_DIR="${PQTL_OUT_DIR:-$PROLONG_OUT_DIR/03_pQTL}"
export MAGMA_OUT_DIR="${MAGMA_OUT_DIR:-$PROLONG_OUT_DIR/04_pathway_magma}"

# Public reference panels (GRCh37 1000G EUR, NCBI37.3 gene locations, MSigDB v2026.1)
export REF_1000G_EUR="${REF_1000G_EUR:-$PROLONG_REF_DIR/1000G_EUR/EUR}"
export MAGMA_GENE_LOC="${MAGMA_GENE_LOC:-$PROLONG_REF_DIR/MAGMA/NCBI37.3.gene.loc}"
export MSIGDB_DIR="${MSIGDB_DIR:-$PROLONG_REF_DIR/MSigDB_v2026.1}"

# Executables
export BCFTOOLS_BIN="${BCFTOOLS_BIN:-bcftools}"
export PLINK2_BIN="${PLINK2_BIN:-plink2}"
export PLINK19_BIN="${PLINK19_BIN:-plink}"
export MAGMA_BIN="${MAGMA_BIN:-magma}"
export PYTHON_BIN="${PYTHON_BIN:-python3}"

# Compute resource defaults
export THREADS="${THREADS:-8}"
export MAX_MEM_MB="${MAX_MEM_MB:-20000}"
