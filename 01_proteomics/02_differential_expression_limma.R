# ==============================================================================
# 01_proteomics/02_differential_expression_limma.R
#
# Manuscript Section:
#   Proteomics data analysis — Differential expression analysis
#
# Purpose:
#   Global differential protein abundance analysis comparing non-progressors
#   (NP, n = 115) vs rapid progressors (RP, n = 45):
#     1. Filter out proteins with 100% missing values across samples.
#     2. Apply Variance Stabilizing Normalization (VSN) via Bioconductor `vsn`
#        without missing-value imputation, and verify homoscedasticity via
#        `meanSdPlot` regression slope (~ 0).
#     3. Fit linear models in `limma`:
#          y_ij = beta_{i,Condition(j)} + gamma_{i,Site(j)} + delta_{i,Sex(j)} + theta_i * Age_j + eps_ij
#        where positive log2FC = higher abundance in non-progressors (NP - RP).
#     4. Apply empirical Bayes variance moderation with intensity-dependent
#        trend fitting and outlier-robust estimation (`trend = TRUE, robust = TRUE`).
#     5. Control global FDR via Benjamini-Hochberg (FDR < 0.05) and compute
#        pairwise Student's t-tests as a naive reference.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(vsn)
  library(openxlsx)
  library(ggplot2)
})

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

ensure_dir(PROT_OUT_DIR)

RUN_TIMESTAMP <- Sys.time()
DATE_STR      <- format(RUN_TIMESTAMP, "%Y-%m-%d")

protein_files <- list.files(PROT_OUT_DIR, pattern = "^Intensity-protein-DIANN-.*\\.csv$", full.names = TRUE)
if (length(protein_files) == 0) {
  stop("No Intensity-protein-DIANN-*.csv matrix found in ", PROT_OUT_DIR, ". Run 01_load_diann.R first.")
}
PROTEIN_FILE      <- sort(protein_files, decreasing = TRUE)[1]
MAPPING_FILE      <- file.path(REF_DIR, "UniProt_idmapping_BLAST.tsv")
METADATA_FILE     <- file.path(DATA_DIR, "Metadata-seer.csv")
CASE_CONTROL_FILE <- file.path(DATA_DIR, "PROLONG_case_controlData.txt")
ANTIBODY_FILE     <- file.path(REF_DIR, "candidate_antibodies_verified.txt")

# ==============================================================================
# 1. LOAD INPUT MATRICES & ALIGN METADATA
# ==============================================================================
protein_dt      <- fread(PROTEIN_FILE)
metadata        <- fread(METADATA_FILE)
case_control_dt <- fread(CASE_CONTROL_FILE)

ANNOTATION_COLS       <- c("UniProtID", "Protein_name", "Genes", "N.Proteotypic.Sequences")
sample_ids_in_protein <- setdiff(colnames(protein_dt), ANNOTATION_COLS)

if (file.exists(MAPPING_FILE)) {
  uniprot_map <- fread(MAPPING_FILE, select = c("From", "Gene Names"))
  setnames(uniprot_map, "Gene Names", "Gene_Names")
  uniprot_map <- unique(uniprot_map, by = "From")
  protein_dt[uniprot_map,
             Genes := fifelse(is.na(Genes) | trimws(Genes) == "", i.Gene_Names, Genes),
             on = .(UniProtID = From)]
}

if (file.exists(ANTIBODY_FILE)) {
  antibody_list <- fread(ANTIBODY_FILE, header = FALSE)$V1
  protein_dt[, Antibody := fifelse(UniProtID %in% antibody_list, 1L, 0L)]
} else {
  protein_dt[, Antibody := 0L]
}

metadata        <- unique(metadata, by = "Sample ID")
case_control_dt <- unique(case_control_dt, by = "PROLONGID")
metadata <- merge(
  metadata,
  case_control_dt[, .(`PROLONGID`, SOURCE, HBA1C)],
  by.x = "Sample ID", by.y = "PROLONGID", all.x = TRUE
)
metadata <- metadata[`Sample ID` %in% sample_ids_in_protein]

metadata[, `:=`(
  Age              = as.numeric(Age),
  custom_sex       = as.factor(custom_sex),
  Plate            = as.factor(Plate),
  custom_StudySite = as.factor(custom_StudySite),
  Condition_clean  = factor(
    fifelse(Condition == "non-progressors", "non_progressors", "progressors"),
    levels = c("non_progressors", "progressors")
  )
)]

# ==============================================================================
# 2. VARIANCE STABILIZING NORMALIZATION (VSN) & HOMOSCEDASTICITY CHECK
# ==============================================================================
all_samples      <- metadata$`Sample ID`
intensity_global <- as.matrix(protein_dt[, ..all_samples])
rownames(intensity_global) <- protein_dt$UniProtID

non_zero_rows    <- rowSums(!is.na(intensity_global)) > 0
intensity_global <- intensity_global[non_zero_rows, , drop = FALSE]

vsn_fit        <- vsnMatrix(intensity_global)
intensity_norm <- predict(vsn_fit, intensity_global)

msd_plot        <- suppressWarnings(meanSdPlot(intensity_norm, plot = FALSE))
msd_data        <- data.table(px = msd_plot$rank, py = msd_plot$sd)
global_sd_slope <- unname(lm(py ~ px, data = msd_data)$coefficients["px"])
message(sprintf("VSN completed (%d proteins x %d samples). meanSdPlot slope = %.3e",
                nrow(intensity_norm), ncol(intensity_norm), global_sd_slope))

# ==============================================================================
# 3. LIMMA LINEAR MODELING & EMPIRICAL BAYES MODERATION
# ==============================================================================
prog_samples     <- metadata[Condition_clean == "progressors",     `Sample ID`]
non_prog_samples <- metadata[Condition_clean == "non_progressors", `Sample ID`]

limma_terms <- c(
  "Condition_clean",
  if (length(unique(na.omit(metadata$custom_StudySite))) > 1) "custom_StudySite",
  if (length(unique(na.omit(metadata$custom_sex))) > 1)       "custom_sex",
  if (length(unique(na.omit(metadata$Age))) > 1)              "Age"
)
limma_formula_str <- paste("~ 0 +", paste(limma_terms, collapse = " + "))

meta_ordered     <- metadata[match(colnames(intensity_norm), `Sample ID`)]
design           <- model.matrix(as.formula(limma_formula_str), data = meta_ordered)
colnames(design) <- gsub("^Condition_clean", "", colnames(design))

fit  <- lmFit(intensity_norm, design)
cmat <- makeContrasts(NonProg_vs_Prog = non_progressors - progressors, levels = design)
fit2 <- eBayes(contrasts.fit(fit, cmat), trend = TRUE, robust = TRUE)

limma_res <- as.data.table(topTable(fit2, number = Inf, adjust.method = "BH"), keep.rownames = "UniProtID")
setnames(limma_res, old = c("logFC", "P.Value", "adj.P.Val"), new = c("LIMMA_logFC", "LIMMA_P.Value", "LIMMA_FDR"))

# Match row order when computing moderated standard error
se_vec <- fit2$stdev.unscaled[, "NonProg_vs_Prog"] * sqrt(fit2$s2.post)
se_dt  <- data.table(UniProtID = names(se_vec), Std_Error = as.numeric(se_vec))
limma_res <- merge(limma_res, se_dt, by = "UniProtID", all.x = TRUE)

# Naive pairwise Student's t-test reference
t_test_pvals <- apply(intensity_norm, 1, function(x) {
  tryCatch(t.test(x[non_prog_samples], x[prog_samples])$p.value, error = function(e) NA_real_)
})
t_test_dt <- data.table(UniProtID = names(t_test_pvals), T_Test_P.Value = t_test_pvals)
limma_res <- merge(limma_res, t_test_dt, by = "UniProtID", all.x = TRUE)

# Group summary statistics (aggregate only; no subject-level output)
summary_stats <- data.table(
  UniProtID  = rownames(intensity_norm),
  N_NP       = rowSums(!is.na(intensity_norm[, non_prog_samples, drop = FALSE])),
  N_RP       = rowSums(!is.na(intensity_norm[, prog_samples,     drop = FALSE])),
  Mean_NP    = round(rowMeans(intensity_norm[, non_prog_samples, drop = FALSE], na.rm = TRUE), 3),
  Mean_RP    = round(rowMeans(intensity_norm[, prog_samples,     drop = FALSE], na.rm = TRUE), 3),
  N_all      = rowSums(!is.na(intensity_norm))
)
summary_stats[, DetRate_NP := round(N_NP / length(non_prog_samples), 3)]
summary_stats[, DetRate_RP := round(N_RP / length(prog_samples),     3)]

global_final <- merge(
  protein_dt[, .(UniProtID, Protein_name, Genes, N.Proteotypic.Sequences, Antibody)],
  limma_res, by = "UniProtID"
)
global_final <- merge(global_final, summary_stats, by = "UniProtID")
setorder(global_final, LIMMA_FDR, na.last = TRUE)

# ==============================================================================
# 4. EXPORT SUMMARY WORKBOOK (BASENAMES ONLY IN METADATA SHEET)
# ==============================================================================
output_path <- file.path(PROT_OUT_DIR, paste0("DEPs_GLOBAL_", DATE_STR, ".xlsx"))

analysis_info <- data.table(
  Category  = c("INPUTS", "INPUTS", "MODEL", "MODEL", "MODEL", "EXECUTION"),
  Parameter = c("Intensity Matrix", "Metadata File", "Formula", "eBayes Moderation", "FDR Method", "Timestamp"),
  Value     = c(
    basename(PROTEIN_FILE),
    basename(METADATA_FILE),
    "~ 0 + Condition + StudySite + Sex + Age (Contrast: NP - RP)",
    "trend = TRUE, robust = TRUE",
    "Benjamini-Hochberg (FDR < 0.05)",
    format(RUN_TIMESTAMP, "%Y-%m-%d %H:%M:%S")
  )
)

cohort_summary <- data.table(
  Cohort               = "PROLONG (Sweden + Denmark)",
  Non_Progressors_NP   = length(non_prog_samples),
  Rapid_Progressors_RP = length(prog_samples),
  Total_Samples        = length(all_samples),
  VSN_SD_Slope         = formatC(global_sd_slope, format = "e", digits = 2),
  Significant_FDR_0.05 = nrow(global_final[LIMMA_FDR < 0.05]),
  Higher_in_NP         = nrow(global_final[LIMMA_FDR < 0.05 & LIMMA_logFC > 0]),
  Higher_in_RP         = nrow(global_final[LIMMA_FDR < 0.05 & LIMMA_logFC < 0])
)

wb <- createWorkbook()
addWorksheet(wb, "All_Cohorts_LIMMA")
writeData(wb, "All_Cohorts_LIMMA", global_final)

addWorksheet(wb, "Model_and_Cohort_Info")
writeData(wb, "Model_and_Cohort_Info", analysis_info)
writeData(wb, "Model_and_Cohort_Info", "COHORT SUMMARY", startRow = nrow(analysis_info) + 3)
writeData(wb, "Model_and_Cohort_Info", cohort_summary, startRow = nrow(analysis_info) + 4)
setColWidths(wb, "Model_and_Cohort_Info", cols = 1:8, widths = "auto")

saveWorkbook(wb, output_path, overwrite = TRUE)
message("Saved differential expression results to: ", basename(output_path))
