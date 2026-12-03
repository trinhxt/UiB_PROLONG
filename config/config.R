# ==============================================================================
# config/config.R
# Centralized, environment-configurable paths for the PROLONG Multi-Omics Pipeline
#
# Usage:
#   All paths default to clean relative directories inside the repository root
#   (./data, ./ref, ./output) and can be overridden via environment variables
#   without editing tracked source code:
#     export PROLONG_DATA_DIR="/path/to/restricted_cohort_data"
#     export PROLONG_REF_DIR="/path/to/public_reference_panels"
#     export PROLONG_OUT_DIR="/path/to/pipeline_outputs"
#     export PLINK19_BIN="/path/to/plink"
# ==============================================================================

resolve_repo_root <- function() {
  env_root <- Sys.getenv("PROLONG_REPO_ROOT", unset = "")
  if (nzchar(env_root) && dir.exists(env_root)) {
    return(normalizePath(env_root, winslash = "/", mustWork = TRUE))
  }
  candidates <- c(".", "..", "../..")
  for (cand in candidates) {
    if (file.exists(file.path(cand, "config", "config.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = TRUE))
    }
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

REPO_ROOT <- resolve_repo_root()

env_or_default <- function(var_name, default_subpath) {
  val <- Sys.getenv(var_name, unset = "")
  if (nzchar(val)) val else file.path(REPO_ROOT, default_subpath)
}

# Core directory roots (override via environment variables for restricted storage)
DATA_DIR <- env_or_default("PROLONG_DATA_DIR", "data")
REF_DIR  <- env_or_default("PROLONG_REF_DIR",  "ref")
OUT_DIR  <- env_or_default("PROLONG_OUT_DIR",  "output")

# Module-specific output subdirectories
PROT_OUT_DIR  <- file.path(OUT_DIR, "01_proteomics")
CLIN_OUT_DIR  <- file.path(OUT_DIR, "02_clinical_integration")
PQTL_OUT_DIR  <- file.path(OUT_DIR, "03_pQTL")
MAGMA_OUT_DIR <- file.path(OUT_DIR, "04_pathway_magma")
MR_OUT_DIR    <- file.path(OUT_DIR, "05_mendelian_randomization")
COLOC_OUT_DIR <- file.path(OUT_DIR, "06_colocalization")

# Reference panels & liftover chains
REF_1000G_EUR      <- Sys.getenv("REF_1000G_EUR", unset = file.path(REF_DIR, "1000G_EUR", "EUR"))
CHAIN_HG19_TO_HG38 <- Sys.getenv("CHAIN_HG19_TO_HG38", unset = file.path(REF_DIR, "liftover", "hg19ToHg38.over.chain"))
GWAS_PUBLIC_DIR    <- Sys.getenv("GWAS_PUBLIC_DIR", unset = file.path(REF_DIR, "GWAS_public"))
EQTL_PUBLIC_DIR    <- Sys.getenv("EQTL_PUBLIC_DIR", unset = file.path(REF_DIR, "eQTL"))

# External binary paths (PLINK v1.9 used for LD clumping and LD correlation matrices)
resolve_plink19 <- function() {
  env_bin <- Sys.getenv("PLINK19_BIN", unset = "")
  if (nzchar(env_bin)) return(env_bin)
  if (requireNamespace("plinkbinr", quietly = TRUE)) {
    bin <- tryCatch(plinkbinr::get_plink_exe(), error = function(e) "")
    if (nzchar(bin)) return(bin)
  }
  Sys.which("plink")
}

PLINK19_BIN <- resolve_plink19()

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}
