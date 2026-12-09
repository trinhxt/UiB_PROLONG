# Shared directory and binary paths for R analysis scripts.
# Override defaults with environment variables (PROLONG_DATA_DIR, PROLONG_REF_DIR, PROLONG_OUT_DIR, PLINK19_BIN).

resolve_repo_root <- function() {
  env_root <- Sys.getenv("PROLONG_REPO_ROOT", unset = "")
  if (nzchar(env_root) && dir.exists(env_root)) {
    return(normalizePath(env_root, winslash = "/", mustWork = TRUE))
  }
  for (cand in c(".", "..", "../..")) {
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

DATA_DIR <- env_or_default("PROLONG_DATA_DIR", "data")
REF_DIR  <- env_or_default("PROLONG_REF_DIR",  "ref")
OUT_DIR  <- env_or_default("PROLONG_OUT_DIR",  "output")

PROT_OUT_DIR  <- file.path(OUT_DIR, "01_proteomics")
CLIN_OUT_DIR  <- file.path(OUT_DIR, "02_clinical_integration")
PQTL_OUT_DIR  <- file.path(OUT_DIR, "03_pQTL")
MAGMA_OUT_DIR <- file.path(OUT_DIR, "04_pathway_magma")
MR_OUT_DIR    <- file.path(OUT_DIR, "05_mendelian_randomization")
COLOC_OUT_DIR       <- file.path(OUT_DIR, "06_colocalization")
EQTL_ENRICH_OUT_DIR <- file.path(OUT_DIR, "07_eQTL_enrichment")

REF_1000G_EUR      <- Sys.getenv("REF_1000G_EUR", unset = file.path(REF_DIR, "1000G_EUR", "EUR"))
CHAIN_HG19_TO_HG38 <- Sys.getenv("CHAIN_HG19_TO_HG38", unset = file.path(REF_DIR, "liftover", "hg19ToHg38.over.chain"))
GWAS_PUBLIC_DIR    <- Sys.getenv("GWAS_PUBLIC_DIR", unset = file.path(REF_DIR, "GWAS_public"))
EQTL_PUBLIC_DIR    <- Sys.getenv("EQTL_PUBLIC_DIR", unset = file.path(REF_DIR, "eQTL"))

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
