# ==============================================================================
# tests/run_synthetic_smoke_test.R
#
# Self-contained runnable smoke check on purely synthetic data (zero real data).
# Verifies end-to-end execution of:
#   1. 01_proteomics/01_load_diann.R (cRAP filtering & NPA/NPB max collapse)
#   2. 01_proteomics/02_differential_expression_limma.R (VSN + limma eBayes)
#   3. 02_clinical_integration/01_proteomics_clinical_associations.R (LM + GLM + FDR)
#   4. 03_pQTL/01_prepare_pheno_covariates.R (Log10 + Z-score + QR rank check)
#   5. 04_pathway_magma/04_filter_and_cluster_pathways.R (Jaccard > 0.5 filter)
# ==============================================================================

# Include user R library if present on Windows
win_user_lib <- Sys.getenv("R_LIBS_USER", unset = "")
if (nzchar(win_user_lib) && dir.exists(win_user_lib)) {
  .libPaths(unique(c(win_user_lib, .libPaths())))
}

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
})

repo_candidates <- c(".", "..")
repo_root <- normalizePath(
  repo_candidates[file.exists(file.path(repo_candidates, "config", "config.R"))][1],
  winslash = "/", mustWork = TRUE
)

cat("[0/5] Parsing syntax of all R scripts in repository ...\n")
r_scripts <- list.files(repo_root, pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
for (rs in r_scripts) parse(file = rs)
cat(sprintf("  -> Parsed %d R scripts with 0 syntax errors.\n", length(r_scripts)))

sandbox <- file.path(tempdir(), paste0("prolong_smoke_", Sys.getpid()))
dir.create(file.path(sandbox, "data"),   recursive = TRUE)
dir.create(file.path(sandbox, "ref"),    recursive = TRUE)
dir.create(file.path(sandbox, "output"), recursive = TRUE)
on.exit(unlink(sandbox, recursive = TRUE, force = TRUE), add = TRUE)

Sys.setenv(
  PROLONG_REPO_ROOT = repo_root,
  PROLONG_DATA_DIR  = file.path(sandbox, "data"),
  PROLONG_REF_DIR   = file.path(sandbox, "ref"),
  PROLONG_OUT_DIR   = file.path(sandbox, "output")
)

set.seed(20261203L)
n_subj <- 40L
n_prot <- 60L
subj_ids <- sprintf("SYNTH_%03d", seq_len(n_subj))

# 1. Simulate double-nanoparticle (NPA + NPB) DIA-NN matrix + cRAP + all-NA row
run_names <- c(paste0(subj_ids, "_NPA.raw"), paste0(subj_ids, "_NPB.raw"))
prot_ids  <- c(sprintf("P%05d", seq_len(n_prot)), "cRAP-P00761", "P99999_ALLNA")
genes     <- c(sprintf("GENE%02d", seq_len(n_prot)), "PRSS1", "NA_GENE")

mat <- matrix(2^rnorm((n_prot + 2L) * length(run_names), mean = 14, sd = 1.5),
              nrow = n_prot + 2L, ncol = length(run_names))
# Inject strong protective signal into first 5 proteins for non-progressors (first 25 subjects)
mat[1:5, 1:25]       <- mat[1:5, 1:25] * 4.0
mat[1:5, 41:65]      <- mat[1:5, 41:65] * 4.0
mat[nrow(mat), ]     <- NA_real_

diann_dt <- data.table(
  Protein.Group            = prot_ids,
  Protein.Ids              = prot_ids,
  Protein.Names            = prot_ids,
  Genes                    = genes,
  First.Protein.Description = paste("Synthetic protein", prot_ids),
  N.Proteotypic.Sequences  = 3L
)
diann_dt <- cbind(diann_dt, as.data.table(mat))
setnames(diann_dt, colnames(diann_dt)[7:ncol(diann_dt)], run_names)
fwrite(diann_dt, file.path(sandbox, "data", "report.pg_matrix.tsv"), sep = "\t")

# 2. Simulate Metadata-seer.csv & PROLONG_case_controlData.txt
cond_vec <- c(rep("non-progressors", 25L), rep("progressors", 15L))
site_vec <- rep(c("SiteA", "SiteB"), length.out = n_subj)
sex_vec  <- rep(c(1L, 1L, 2L, 2L), length.out = n_subj)
age_vec  <- round(rnorm(n_subj, mean = 55, sd = 8), 1)

meta_seer <- rbind(
  data.table(`MS_file_name` = paste0(subj_ids, "_NPA.raw"), `Sample ID` = subj_ids,
             Condition = cond_vec, custom_StudySite = site_vec, custom_sex = sex_vec, Age = age_vec, Plate = "P1"),
  data.table(`MS_file_name` = paste0(subj_ids, "_NPB.raw"), `Sample ID` = subj_ids,
             Condition = cond_vec, custom_StudySite = site_vec, custom_sex = sex_vec, Age = age_vec, Plate = "P1")
)
fwrite(meta_seer, file.path(sandbox, "data", "Metadata-seer.csv"))

cc_dt <- data.table(
  PROLONGID  = subj_ids,
  SEX        = sex_vec,
  SOURCE     = site_vec,
  AGEatVisit = age_vec,
  ProgType   = ifelse(cond_vec == "non-progressors", "non", "progressors"),
  HBA1C      = round(rnorm(n_subj, 60, 10), 1)
)
fwrite(cc_dt, file.path(sandbox, "data", "PROLONG_case_controlData.txt"), sep = "\t")

# 3. Simulate PROLONG_characteristics.xlsx & Column-labels.xlsx
char_dt <- data.table(
  `Sample ID`  = subj_ids,
  custom_sex   = as.character(sex_vec),
  GADApositive = rep(c("Yes", "No"), length.out = n_subj),
  HYPERTENSION = rep(c(0, 1), length.out = n_subj),
  SMOKE        = rep(c(0, 1), length.out = n_subj),
  eGDR         = rnorm(n_subj, 7.5, 1.8),
  HSI          = rnorm(n_subj, 34, 4),
  HBA1C        = cc_dt$HBA1C
)
write.xlsx(char_dt, file.path(sandbox, "data", "PROLONG_characteristics.xlsx"))

cl_dt <- data.table(
  Column = c("Sample ID", "custom_sex", "GADApositive", "HYPERTENSION", "SMOKE", "eGDR", "HSI", "HBA1C"),
  Marker = c("SampleID",  "Clinical",   "Clinical",     "Clinical",     "Clinical", "Indice", "Indice", "Glycemic")
)
write.xlsx(cl_dt, file.path(sandbox, "data", "Column-labels.xlsx"))

# ==============================================================================
# EXECUTE & ASSERT PIPELINE STAGES
# ==============================================================================
cat("[1/5] Testing 01_proteomics/01_load_diann.R ...\n")
source(file.path(repo_root, "01_proteomics", "01_load_diann.R"), local = new.env(parent = globalenv()))
prot_out_files <- list.files(file.path(sandbox, "output", "01_proteomics"), pattern = "^Intensity-protein-DIANN-.*\\.csv$", full.names = TRUE)
stopifnot(length(prot_out_files) == 1L)
collapsed <- fread(prot_out_files[1])
stopifnot(nrow(collapsed) == n_prot) # cRAP and ALLNA excluded
stopifnot(ncol(collapsed) == n_subj + 4L)

cat("[2/5] Testing 01_proteomics/02_differential_expression_limma.R ...\n")
source(file.path(repo_root, "01_proteomics", "02_differential_expression_limma.R"), local = new.env(parent = globalenv()))
dep_files <- list.files(file.path(sandbox, "output", "01_proteomics"), pattern = "^DEPs_GLOBAL_.*\\.xlsx$", full.names = TRUE)
stopifnot(length(dep_files) == 1L)
dep_res <- as.data.table(read.xlsx(dep_files[1], sheet = "All_Cohorts_LIMMA"))
stopifnot(nrow(dep_res) == n_prot)
stopifnot(sum(dep_res$LIMMA_FDR < 0.05, na.rm = TRUE) >= 1L)

cat("[3/5] Testing 02_clinical_integration/01_proteomics_clinical_associations.R ...\n")
source(file.path(repo_root, "02_clinical_integration", "01_proteomics_clinical_associations.R"), local = new.env(parent = globalenv()))
clin_files <- list.files(file.path(sandbox, "output", "02_clinical_integration"), pattern = "^Association_Proteomics_Clinical_.*\\.xlsx$", full.names = TRUE)
stopifnot(length(clin_files) == 1L)

cat("[4/5] Testing 03_pQTL/01_prepare_pheno_covariates.R ...\n")
source(file.path(repo_root, "03_pQTL", "01_prepare_pheno_covariates.R"), local = new.env(parent = globalenv()))
pheno_pqtl <- fread(file.path(sandbox, "output", "03_pQTL", "pheno", "pheno.txt"))
covar_pqtl <- fread(file.path(sandbox, "output", "03_pQTL", "pheno", "covariate.txt"))
stopifnot(nrow(pheno_pqtl) == n_subj, ncol(pheno_pqtl) == n_prot + 1L)
stopifnot(all(c("IID", "SEX", "SOURCE", "AGEatVisit", "ProgType") %in% names(covar_pqtl)))

cat("[5/5] Testing 04_pathway_magma Jaccard redundancy filter ...\n")
magma_env <- new.env(parent = globalenv())
sys.source(file.path(repo_root, "04_pathway_magma", "04_filter_and_cluster_pathways.R"), envir = magma_env)
pw_test <- c(
  "REACTOME_REGULATION_OF_LIPID_METABOLISM",
  "GOBP_REGULATION_OF_LIPID_METABOLISM_PROCESS",
  "KEGG_PURINE_NUCLEOSIDE_BIOSYNTHESIS"
)
kept_pw <- magma_env$reduce_redundancy_jaccard(pw_test, c(1e-6, 1e-4, 1e-5), threshold = 0.5)
stopifnot(identical(kept_pw, c("REACTOME_REGULATION_OF_LIPID_METABOLISM", "KEGG_PURINE_NUCLEOSIDE_BIOSYNTHESIS")))

cat("ALL 5 SYNTHETIC SMOKE TESTS PASSED SUCCESSFULLY.\n")
