# ==============================================================================
# 03_pQTL/01_prepare_pheno_covariates.R
#
# Manuscript Section:
#   Protein Quantitative Trait Loci analysis — Genome-Wide Association Analysis
#
# Purpose:
#   Prepare normalized proteomic phenotypes and clinical covariates for pQTL
#   genome-wide association testing:
#     - Proteomic features: zero-to-NA guard, log10 transformation, and Z-score
#       normalization per protein across subjects.
#     - Clinical covariates: sex, age at visit, source cohort site (numeric
#       factor), and progression status (recoded as 1 = non-progressors,
#       2 = rapid progressors).
#     - Pre-flight complete-case sample size (N > 30) and QR matrix-rank
#       multicollinearity checks to prevent degenerate regressions.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(openxlsx)
})

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

PHENO_OUT_DIR <- file.path(PQTL_OUT_DIR, "pheno")
ensure_dir(PHENO_OUT_DIR)

# ==============================================================================
# 1. LOCATE INPUT FILES
# ==============================================================================
protein_files <- list.files(PROT_OUT_DIR, pattern = "^Intensity-protein-DIANN-.*\\.csv$", full.names = TRUE)
if (length(protein_files) == 0) {
  protein_files <- list.files(DATA_DIR, pattern = "^Intensity-protein-DIANN-.*\\.csv$", full.names = TRUE)
}
if (length(protein_files) == 0) stop("No Intensity-protein-DIANN-*.csv matrix found.")
protein_file <- sort(protein_files, decreasing = TRUE)[1]

cc_file <- file.path(DATA_DIR, "PROLONG_case_controlData.txt")
if (!file.exists(cc_file)) stop("Missing clinical covariate file: ", cc_file)

protein_intensity_wide <- fread(protein_file)
case_control_raw       <- fread(cc_file)

# Harmonize primary protein ID column name across pipeline stages
if ("UniProtID" %in% names(protein_intensity_wide) && !("Protein.Group" %in% names(protein_intensity_wide))) {
  setnames(protein_intensity_wide, "UniProtID", "Protein.Group")
}

# ==============================================================================
# 2. FORMAT CLINICAL COVARIATES (SEX, SOURCE, AGE AT VISIT, PROGRESSION STATUS)
# ==============================================================================
covariates_plink <- case_control_raw %>%
  select(PROLONGID, SEX, SOURCE, AGEatVisit, ProgType) %>%
  mutate(across(everything(), ~ replace(., is.na(.) | . == "-", NA))) %>%
  mutate(
    SEX        = as.numeric(SEX),
    SOURCE     = as.numeric(factor(SOURCE)),
    AGEatVisit = as.numeric(AGEatVisit),
    ProgType   = case_when(
      ProgType == "non"         ~ 1,
      ProgType == "progressors" ~ 2,
      TRUE                      ~ NA_real_
    ),
    IID = paste0(PROLONGID, "_", PROLONGID)
  ) %>%
  select(IID, SEX, SOURCE, AGEatVisit, ProgType) %>%
  as_tibble()

covar_cols_to_check <- setdiff(names(covariates_plink), c("IID", "ProgType"))
zero_var_cols <- sapply(covariates_plink[covar_cols_to_check], function(x) length(unique(na.omit(x))) <= 1)
if (any(zero_var_cols)) {
  covariates_plink <- covariates_plink %>% select(-all_of(names(zero_var_cols)[zero_var_cols]))
}

fwrite(as.data.table(covariates_plink),
       file = file.path(PHENO_OUT_DIR, "covariate.txt"), sep = "\t", quote = FALSE, na = "NA")
fwrite(as.data.table(select(covariates_plink, -ProgType)),
       file = file.path(PHENO_OUT_DIR, "covariate_cc.txt"), sep = "\t", quote = FALSE, na = "NA")
fwrite(as.data.table(select(covariates_plink, IID, ProgType)),
       file = file.path(PHENO_OUT_DIR, "pheno_cc.txt"), sep = "\t", quote = FALSE, na = "NA")

# ==============================================================================
# 3. LOG-TRANSFORM & Z-SCORE NORMALIZE PROTEOMIC PHENOTYPES
# ==============================================================================
protein_subject_level <- protein_intensity_wide %>%
  select(-any_of(c("Genes", "First.Protein.Description", "Protein_name", "N.Proteotypic.Sequences"))) %>%
  pivot_longer(cols = -Protein.Group, names_to = "Sample ID", values_to = "Intensity") %>%
  pivot_wider(names_from = Protein.Group, values_from = Intensity)

protein_pheno_plink_linear <- protein_subject_level %>%
  mutate(across(-`Sample ID`, ~ na_if(as.numeric(.x), 0))) %>%
  mutate(across(-`Sample ID`, ~ log10(.x))) %>%
  mutate(across(-`Sample ID`, ~ (.x - mean(.x, na.rm = TRUE)) / sd(.x, na.rm = TRUE))) %>%
  as.data.frame(check.names = FALSE) %>%
  mutate(IID = paste0(`Sample ID`, "_", `Sample ID`)) %>%
  select(IID, everything(), -`Sample ID`)

# ==============================================================================
# 4. COMPLETE-CASE & FULL-RANK MULTICOLLINEARITY VERIFICATION
# ==============================================================================
initial_proteins     <- setdiff(names(protein_pheno_plink_linear), "IID")
covar_cols_all       <- setdiff(names(covariates_plink), "IID")
min_required_samples <- max(30L, length(covar_cols_all) + 2L)

safe_proteins <- character(0)
for (prot in initial_proteins) {
  prot_vals        <- protein_pheno_plink_linear[[prot]]
  non_missing_iids <- protein_pheno_plink_linear$IID[is.finite(prot_vals)]
  sub_covar        <- covariates_plink[covariates_plink$IID %in% non_missing_iids, ]
  sub_complete     <- sub_covar[complete.cases(sub_covar[, covar_cols_all]), ]

  if (nrow(sub_complete) <= min_required_samples) next

  prot_complete_vals <- protein_pheno_plink_linear[[prot]][
    protein_pheno_plink_linear$IID %in% sub_complete$IID
  ]
  if (length(unique(prot_complete_vals)) <= 1) next

  if (any(sapply(sub_complete[, covar_cols_all, drop = FALSE], function(z) length(unique(z)) <= 1))) next

  dm <- tryCatch(model.matrix(~ ., data = sub_complete[, covar_cols_all, drop = FALSE]), error = function(e) NULL)
  if (!is.null(dm) && qr(dm)$rank == ncol(dm)) {
    safe_proteins <- c(safe_proteins, prot)
  }
}

pheno <- protein_pheno_plink_linear %>% select(IID, any_of(safe_proteins))
fwrite(as.data.table(pheno),
       file = file.path(PHENO_OUT_DIR, "pheno.txt"), sep = "\t", quote = FALSE, na = "NA")

message(sprintf("Exported %d normalized protein phenotypes and covariates to %s",
                length(safe_proteins), PHENO_OUT_DIR))
