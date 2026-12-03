# ==============================================================================
# 02_clinical_integration/01_proteomics_clinical_associations.R
#
# Manuscript Section:
#   Proteomics data analysis — Integration of Clinical and Metabolic Phenotypes
#
# Purpose:
#   Evaluate associations between VSN-normalized circulating protein abundances
#   (independent variable X_i) and clinical/metabolic phenotypes (dependent
#   variable Y_i: metabolomics, blood lipids, liver enzymes, cytokines,
#   chemokines, and metabolic indices eGDR, HSI, FLI, TG/HDL):
#     - Continuous biomarkers: Y_i = beta_0 + beta_1 * X_i + eps_i (two-tailed t-test)
#     - Binary biomarkers (sex, GADA status, hypertension, smoking):
#         ln(p_i / (1 - p_i)) = beta_0 + beta_1 * X_i (Wald z-test)
#     - Minimum >= 5 paired observations per protein-biomarker pair (pairwise deletion).
#     - Multiple testing correction via Benjamini-Hochberg both globally (across
#       all tested pairs) and biomarker-specifically (within each marker).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
  library(vsn)
})

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

ensure_dir(CLIN_OUT_DIR)

RUN_TIMESTAMP <- Sys.time()
DATE_STR      <- format(RUN_TIMESTAMP, "%Y-%m-%d")

protein_files <- list.files(PROT_OUT_DIR, pattern = "^Intensity-protein-DIANN-.*\\.csv$", full.names = TRUE)
if (length(protein_files) == 0) {
  stop("No Intensity-protein-DIANN-*.csv matrix found in ", PROT_OUT_DIR)
}
PROTEIN_FILE <- sort(protein_files, decreasing = TRUE)[1]
CHAR_FILE    <- file.path(DATA_DIR, "PROLONG_characteristics.xlsx")
CL_FILE      <- file.path(DATA_DIR, "Column-labels.xlsx")

if (!file.exists(CHAR_FILE)) stop("Missing clinical characteristics file: ", CHAR_FILE)
if (!file.exists(CL_FILE))   stop("Missing column classification file: ", CL_FILE)

# ==============================================================================
# 1. LOAD & ALIGN PROTEOMICS AND CLINICAL MATRICES
# ==============================================================================
protein_dt <- fread(PROTEIN_FILE)
char_df    <- read.xlsx(CHAR_FILE, sheet = 1)
cl_df      <- read.xlsx(CL_FILE, sheet = 1)

ANNOTATION_COLS <- c("UniProtID", "Protein_name", "Genes", "N.Proteotypic.Sequences")
sample_ids      <- setdiff(colnames(protein_dt), ANNOTATION_COLS)

selected_markers <- cl_df[!(cl_df$Marker %in% c("SampleID", "Condition", "Site", "Antibody", "Not_important")), ]

char_dt <- as.data.table(char_df)
char_dt <- char_dt[Sample.ID %in% sample_ids]
char_dt <- char_dt[match(sample_ids, Sample.ID)]
if (!identical(char_dt$Sample.ID, sample_ids)) {
  stop("Sample alignment mismatch between proteomics matrix and clinical phenotypes.")
}

# ==============================================================================
# 2. CLEAN CLINICAL & METABOLIC VARIABLES
# ==============================================================================
cleaned_biomarkers <- list()
biomarker_types    <- list()

for (i in seq_len(nrow(selected_markers))) {
  col    <- gsub("Sample ID", "Sample.ID", selected_markers$Column[i])
  marker <- selected_markers$Marker[i]
  if (!(col %in% colnames(char_dt))) next

  val <- char_dt[[col]]
  if (col %in% c("SDscore", "IGFBP1")) {
    val <- as.numeric(gsub(",", ".", val))
  } else if (col == "GADApositive") {
    val <- ifelse(val == "Yes", 1, ifelse(val == "No", 0, NA_real_))
  } else if (col == "custom_sex") {
    val <- ifelse(val == "1", 0, ifelse(val == "2", 1, NA_real_))
  } else {
    val <- suppressWarnings(as.numeric(val))
  }

  if (sum(!is.na(val)) >= 5) {
    cleaned_biomarkers[[col]] <- val
    biomarker_types[[col]]    <- marker
  }
}

binary_cols     <- intersect(c("GADApositive", "HYPERTENSION", "custom_sex", "SMOKE"), names(cleaned_biomarkers))
continuous_cols <- setdiff(names(cleaned_biomarkers), binary_cols)

get_biomarker_details <- function(col_name) {
  mappings <- list(
    custom_sex            = list(name = "Sex", acronym = "custom_sex", unit = "Category"),
    eGDR                  = list(name = "Estimated Glucose Disposal Rate", acronym = "eGDR", unit = "mg/kg/min"),
    Age                   = list(name = "Age", acronym = "Age", unit = "years"),
    GADApositive          = list(name = "Glutamic Acid Decarboxylase Antibodies Positive", acronym = "GADA+", unit = "Yes/No"),
    "Mannose.umol/L"      = list(name = "Mannose", acronym = "Mannose", unit = "umol/L"),
    "Glucose.mmol/L"      = list(name = "Glucose", acronym = "Glucose", unit = "mmol/L"),
    APOC3                 = list(name = "Apolipoprotein C-III", acronym = "APOC3", unit = "mg/L"),
    "Eotaxin..pg.ml."     = list(name = "Eotaxin", acronym = "Eotaxin", unit = "pg/mL"),
    "IFN.a..pg.ml."       = list(name = "Interferon alpha", acronym = "IFN-a", unit = "pg/mL"),
    "IL.2R..pg.ml."       = list(name = "Interleukin-2 receptor", acronym = "IL-2R", unit = "pg/mL"),
    "MCP.1..pg.ml."       = list(name = "Monocyte chemoattractant protein-1", acronym = "MCP-1", unit = "pg/mL"),
    IGF1                  = list(name = "Insulin-like Growth Factor 1", acronym = "IGF-1", unit = "ug/L"),
    SDscore               = list(name = "IGF-1 Standard Deviation Score", acronym = "SDscore", unit = "Score"),
    IGFBP1                = list(name = "Insulin-like Growth Factor-Binding Protein 1", acronym = "IGFBP-1", unit = "ug/L"),
    ALAT                  = list(name = "Alanine Aminotransferase", acronym = "ALAT/ALT", unit = "U/L"),
    ASAT                  = list(name = "Aspartate Aminotransferase", acronym = "ASAT/AST", unit = "U/L"),
    GGT                   = list(name = "Gamma-Glutamyltransferase", acronym = "GGT", unit = "U/L"),
    HSI                   = list(name = "Hepatic Steatosis Index", acronym = "HSI", unit = "Score"),
    FLI                   = list(name = "Fatty Liver Index", acronym = "FLI", unit = "Score"),
    "NEFA..mEq.L."        = list(name = "Non-Esterified Fatty Acids", acronym = "NEFA", unit = "mEq/L"),
    "Glycerol..mmol.L."   = list(name = "Glycerol", acronym = "Glycerol", unit = "mmol/L"),
    "Glucagon..pg.ml."    = list(name = "Glucagon", acronym = "Glucagon", unit = "pg/mL"),
    "Lactate..mM."        = list(name = "Lactate", acronym = "Lactate", unit = "mM"),
    "b.OH.butyrate..mM."  = list(name = "beta-Hydroxybutyrate (mM)", acronym = "BOHB", unit = "mM"),
    "Alanine..mM."        = list(name = "Alanine (mM)", acronym = "Alanine", unit = "mM"),
    "Pyruvate..mM."       = list(name = "Pyruvate", acronym = "Pyruvate", unit = "mM"),
    SMOKE                 = list(name = "Smoking Status", acronym = "SMOKE", unit = "Category"),
    AGEatVisit            = list(name = "Age at Visit", acronym = "AGEatVisit", unit = "years"),
    Alanine               = list(name = "Alanine (uM)", acronym = "Alanine", unit = "umol/L"),
    Glu                   = list(name = "Glutamate", acronym = "Glu", unit = "umol/L"),
    Gln                   = list(name = "Glutamine", acronym = "Gln", unit = "umol/L"),
    Serine                = list(name = "Serine", acronym = "Serine", unit = "umol/L"),
    Glycine               = list(name = "Glycine", acronym = "Glycine", unit = "umol/L"),
    AOHBut                = list(name = "alpha-Hydroxybutyrate", acronym = "AOHBut", unit = "umol/L"),
    BOHBut                = list(name = "beta-Hydroxybutyrate (uM)", acronym = "BOHBut", unit = "umol/L"),
    GlyA                  = list(name = "Glycoprotein Acetyls", acronym = "GlyA", unit = "mmol/L"),
    Gly3P                 = list(name = "Glycerol-3-Phosphate", acronym = "Gly3P", unit = "umol/L"),
    Atoc                  = list(name = "alpha-Tocopherol", acronym = "Atoc", unit = "umol/L"),
    HEIGHT                = list(name = "Height", acronym = "HEIGHT", unit = "cm"),
    WEIGHT                = list(name = "Weight", acronym = "WEIGHT", unit = "kg"),
    BMI                   = list(name = "Body Mass Index", acronym = "BMI", unit = "kg/m2"),
    WAIST                 = list(name = "Waist Circumference", acronym = "WAIST", unit = "cm"),
    HIP                   = list(name = "Hip Circumference", acronym = "HIP", unit = "cm"),
    FPGLUC                = list(name = "Fasting Plasma Glucose", acronym = "FPGLUC", unit = "mmol/L"),
    HBA1C                 = list(name = "Glycated Hemoglobin", acronym = "HbA1c", unit = "mmol/mol"),
    CHOL                  = list(name = "Total Cholesterol", acronym = "CHOL", unit = "mmol/L"),
    HDL                   = list(name = "High-Density Lipoprotein Cholesterol", acronym = "HDL", unit = "mmol/L"),
    LDL                   = list(name = "Low-Density Lipoprotein Cholesterol", acronym = "LDL", unit = "mmol/L"),
    TRIGL                 = list(name = "Triglycerides", acronym = "TRIGL", unit = "mmol/L"),
    AGEatDMdg             = list(name = "Age at Diabetes Diagnosis", acronym = "AGEatDMdg", unit = "years"),
    eGFRcalc              = list(name = "Estimated Glomerular Filtration Rate", acronym = "eGFR", unit = "mL/min/1.73m2"),
    SBPSIT                = list(name = "Systolic Blood Pressure (Sitting)", acronym = "SBPSIT", unit = "mmHg"),
    SBPSTAND              = list(name = "Systolic Blood Pressure (Standing)", acronym = "SBPSTAND", unit = "mmHg"),
    DBPSIT                = list(name = "Diastolic Blood Pressure (Sitting)", acronym = "DBPSIT", unit = "mmHg"),
    DBPSTAND              = list(name = "Diastolic Blood Pressure (Standing)", acronym = "DBPSTAND", unit = "mmHg"),
    PPSIT                 = list(name = "Pulse Pressure (Sitting)", acronym = "PPSIT", unit = "mmHg"),
    PPSTAND               = list(name = "Pulse Pressure (Standing)", acronym = "PPSTAND", unit = "mmHg"),
    HYPERTENSION          = list(name = "Hypertension Status", acronym = "HYPERTENSION", unit = "Yes/No"),
    HBA1Cpercentage       = list(name = "HbA1c Percentage", acronym = "HbA1c%", unit = "%"),
    TGHDL                 = list(name = "Triglyceride to HDL Ratio", acronym = "TG/HDL", unit = "Ratio"),
    CPEPT                 = list(name = "C-peptide", acronym = "C-peptide", unit = "nmol/L")
  )
  if (col_name %in% names(mappings)) {
    m <- mappings[[col_name]]
    data.table(Biomarker = col_name, Full_Name = m$name, Acronym = m$acronym, Unit = m$unit)
  } else {
    data.table(Biomarker = col_name, Full_Name = col_name, Acronym = col_name, Unit = "N/A")
  }
}

biomarker_details_dt <- rbindlist(lapply(names(cleaned_biomarkers), get_biomarker_details))

# ==============================================================================
# 3. VSN NORMALIZATION OF RAW DIA-NN PROTEIN INTENSITIES
# ==============================================================================
intensity_raw <- as.matrix(protein_dt[, ..sample_ids])
rownames(intensity_raw) <- protein_dt$UniProtID
intensity_raw <- intensity_raw[rowSums(!is.na(intensity_raw)) > 0, , drop = FALSE]

vsn_fit        <- vsnMatrix(intensity_raw)
intensity_norm <- predict(vsn_fit, intensity_raw)

# ==============================================================================
# 4. PER-PROTEIN, PER-BIOMARKER REGRESSION MODELS (PAIRWISE N >= 5)
# ==============================================================================
results_lm_list <- list()
for (bm in continuous_cols) {
  y_val     <- cleaned_biomarkers[[bm]]
  valid_idx <- which(!is.na(y_val))
  y_sub     <- y_val[valid_idx]
  X_sub     <- intensity_norm[, valid_idx, drop = FALSE]

  # Pairwise-deletion sample-specific means and SDs for exact simple linear regression
  r   <- as.vector(suppressWarnings(cor(t(X_sub), y_sub, use = "pairwise.complete.obs")))
  N   <- rowSums(!is.na(X_sub))
  sdx <- apply(X_sub, 1, sd, na.rm = TRUE)
  # Biomarker SD computed on the exact non-missing paired observations for each protein
  sdy <- apply(!is.na(X_sub), 1, function(mask) if (sum(mask) >= 2) sd(y_sub[mask]) else NA_real_)

  b1    <- r * sdy / sdx
  se    <- (sdy / sdx) * sqrt(pmax(1 - r^2, 0) / pmax(N - 2, 1))
  t_val <- r * sqrt(pmax(N - 2, 0) / pmax(1 - r^2, 1e-15))
  p_val <- 2 * pt(-abs(t_val), df = pmax(N - 2, 1))

  invalid_mask <- N < 5 | is.na(sdx) | sdx == 0 | is.na(sdy) | sdy == 0
  b1[invalid_mask]    <- NA_real_
  se[invalid_mask]    <- NA_real_
  t_val[invalid_mask] <- NA_real_
  p_val[invalid_mask] <- NA_real_

  results_lm_list[[bm]] <- data.table(
    UniProtID  = rownames(X_sub),
    Biomarker  = bm,
    Estimate   = b1,
    Std_Error  = se,
    Statistic  = t_val,
    P_Value    = p_val,
    N_Samples  = N,
    Model_Type = "Linear Regression"
  )
}
results_lm <- rbindlist(results_lm_list)

results_glm_list <- list()
for (bm in binary_cols) {
  y_val     <- cleaned_biomarkers[[bm]]
  valid_idx <- which(!is.na(y_val))
  y_sub     <- y_val[valid_idx]
  X_sub     <- intensity_norm[, valid_idx, drop = FALSE]

  n_prot    <- nrow(X_sub)
  b1        <- rep(NA_real_, n_prot)
  se        <- rep(NA_real_, n_prot)
  z_val     <- rep(NA_real_, n_prot)
  p_val     <- rep(NA_real_, n_prot)
  N_samples <- integer(n_prot)

  for (i in seq_len(n_prot)) {
    x_val        <- X_sub[i, ]
    comp         <- which(!is.na(x_val))
    N_samples[i] <- length(comp)
    if (length(comp) >= 5 && sd(x_val[comp]) > 0 && length(unique(y_sub[comp])) == 2) {
      fit <- tryCatch(glm(y_sub[comp] ~ x_val[comp], family = binomial), error = function(e) NULL)
      if (!is.null(fit)) {
        cs <- summary(fit)$coefficients
        if (nrow(cs) >= 2) {
          b1[i]    <- cs[2, 1]
          se[i]    <- cs[2, 2]
          z_val[i] <- cs[2, 3]
          p_val[i] <- cs[2, 4]
        }
      }
    }
  }

  results_glm_list[[bm]] <- data.table(
    UniProtID  = rownames(X_sub),
    Biomarker  = bm,
    Estimate   = b1,
    Std_Error  = se,
    Statistic  = z_val,
    P_Value    = p_val,
    N_Samples  = N_samples,
    Model_Type = "Logistic Regression"
  )
}
results_glm <- rbindlist(results_glm_list)

results <- rbind(results_lm, results_glm, fill = TRUE)

# ==============================================================================
# 5. GLOBAL & PER-BIOMARKER BENJAMINI-HOCHBERG FDR CORRECTION
# ==============================================================================
biomarker_map <- data.table(
  Biomarker       = names(cleaned_biomarkers),
  Biomarker_Group = unlist(biomarker_types)
)
results <- merge(results, biomarker_map, by = "Biomarker", all.x = TRUE)

results[, FDR_global       := p.adjust(P_Value, method = "BH")]
results[, FDR_by_biomarker := p.adjust(P_Value, method = "BH"), by = Biomarker]

results     <- merge(results, biomarker_details_dt, by = "Biomarker", all.x = TRUE)
annotations <- protein_dt[, ..ANNOTATION_COLS]
results     <- merge(annotations, results, by = "UniProtID", all.y = TRUE)

significant_results <- results[!is.na(P_Value) & P_Value < 0.05]
setorder(significant_results, P_Value, na.last = TRUE)

output_results <- significant_results[, .(
  UniProtID,
  Genes,
  Protein_name,
  N.Proteotypic.Sequences,
  Biomarker = Full_Name,
  Biomarker_Group,
  Estimate,
  Std_Error,
  Statistic,
  P_Value,
  FDR_global,
  FDR_by_biomarker,
  N_Samples,
  Model_Type
)]

# ==============================================================================
# 6. EXPORT ASSOCIATION WORKBOOK
# ==============================================================================
output_path <- file.path(CLIN_OUT_DIR, paste0("Association_Proteomics_Clinical_", DATE_STR, ".xlsx"))

analysis_info <- data.table(
  Category  = c("INPUTS", "INPUTS", "MODELING", "MODELING", "SUMMARY", "SUMMARY"),
  Parameter = c("Protein Matrix", "Phenotype Matrix", "Normalization", "Regression Framework",
                "Total Pairs Tested", "Nominal P < 0.05 Pairs"),
  Value     = c(
    basename(PROTEIN_FILE),
    basename(CHAR_FILE),
    "Variance Stabilizing Normalization (VSN)",
    "Linear Regression (Continuous, t-test) & Logistic Regression (Binary, Wald z-test); min N >= 5",
    as.character(sum(!is.na(results$P_Value))),
    as.character(nrow(output_results))
  )
)

biomarker_summary <- biomarker_details_dt[, .(
  Full_Name,
  Acronym,
  Biomarker_Group      = sapply(Biomarker, function(x) biomarker_types[[x]]),
  Unit,
  Model_Used           = ifelse(Biomarker %in% binary_cols, "Logistic Regression", "Linear Regression"),
  `Model equation`     = ifelse(Biomarker %in% binary_cols, paste0("logit(", Acronym, ") ~ Protein"), paste0(Acronym, " ~ Protein")),
  N_Patients_Available = sapply(Biomarker, function(x) sum(!is.na(cleaned_biomarkers[[x]])))
)]

wb <- createWorkbook()
addWorksheet(wb, "Association_Results")
writeData(wb, "Association_Results", output_results)

addWorksheet(wb, "Model_and_Cohort_Info")
writeData(wb, "Model_and_Cohort_Info", analysis_info)
writeData(wb, "Model_and_Cohort_Info", "BIOMARKER SUMMARY", startRow = nrow(analysis_info) + 3)
writeData(wb, "Model_and_Cohort_Info", biomarker_summary, startRow = nrow(analysis_info) + 4)
setColWidths(wb, "Model_and_Cohort_Info", cols = 1:7, widths = "auto")

saveWorkbook(wb, output_path, overwrite = TRUE)
message("Saved clinical-proteomics association report to: ", basename(output_path))
