# ==============================================================================
# 01_proteomics/01_load_diann.R
#
# Manuscript Section:
#   Proteomics data analysis — Protein Identification
#
# Purpose:
#   ETL and quality-control pipeline for DIA-NN (v2.3.2) plasma proteomics data
#   acquired across 344 DIA runs (320 sample runs from 160 PROLONG participants
#   profiled with Seer Proteograph XT nanoparticles NPA and NPB, plus 24 QC/blank
#   runs):
#     1. Remove protein groups with 100% missingness across raw MS runs.
#     2. Standardize MS run headers to base filenames.
#     3. Exclude cRAP-tagged contaminant protein groups.
#     4. Simplify semicolon-delimited Protein.Group identifiers to primary UniProt IDs
#        and rescue missing gene symbols via UniProt reference mapping.
#     5. Retain study cohort samples (non-progressors and rapid progressors) and
#        aggregate nanoparticle fractions (NPA & NPB) to the biological sample
#        level by retaining the maximum intensity (recording NA only when both
#        nanoparticle runs are missing).
#     6. Exclude any protein with 100% missingness across final biological samples.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

# Load centralized configuration
config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R. Run from repo root or module directory.")
source(config_file)

ensure_dir(PROT_OUT_DIR)

DIANN_PATH      <- file.path(DATA_DIR, "report.pg_matrix.tsv")
METADATA_PATH   <- file.path(DATA_DIR, "Metadata-seer.csv")
UNIPROT_MAP     <- file.path(REF_DIR, "UniProt_idmapping_BLAST.tsv")

if (!file.exists(DIANN_PATH))    stop("Missing DIA-NN report matrix: ", DIANN_PATH)
if (!file.exists(METADATA_PATH)) stop("Missing sample metadata file: ", METADATA_PATH)

# ==============================================================================
# 1. LOAD RAW DIA-NN MATRIX & REMOVE ALL-NA ROWS
# ==============================================================================
data     <- fread(DIANN_PATH)
metadata <- fread(METADATA_PATH)

message(sprintf("Loaded raw DIA-NN matrix: %d protein groups x %d total columns.", nrow(data), ncol(data)))

intensity_cols <- colnames(data)[7:ncol(data)]
all_na_mask    <- rowSums(is.na(data[, ..intensity_cols])) == length(intensity_cols)
if (any(all_na_mask)) {
  data <- data[!all_na_mask, ]
  message(sprintf("Removed %d protein groups with 100%% missingness across raw runs.", sum(all_na_mask)))
}

# ==============================================================================
# 2. CLEAN MS RUN HEADERS & REMOVE cRAP CONTAMINANTS
# ==============================================================================
sample_cols_raw   <- colnames(data)[7:ncol(data)]
sample_base_names <- tools::file_path_sans_ext(basename(sample_cols_raw))

if (any(is.na(sample_base_names))) {
  stop("Header cleaning produced NA run names.")
}
if (anyDuplicated(sample_base_names)) {
  warning("Detected duplicated MS run base names: ", sum(duplicated(sample_base_names)))
}
setnames(data, old = sample_cols_raw, new = sample_base_names)

initial_protein_count <- nrow(data)
data <- data[!grepl("cRAP-", Protein.Group)]
message(sprintf("Removed %d cRAP contaminant entries (%d protein groups retained).",
                initial_protein_count - nrow(data), nrow(data)))

# ==============================================================================
# 3. SIMPLIFY UNIPROT IDENTIFIERS & RESCUE MISSING GENE SYMBOLS
# ==============================================================================
data[, Protein.Group := sub(";.*", "", Protein.Group)]

if (file.exists(UNIPROT_MAP)) {
  uniprot_map <- fread(UNIPROT_MAP, select = c("From", "Gene Names"))
  setnames(uniprot_map, "Gene Names", "Gene_Names")
  uniprot_map <- unique(uniprot_map, by = "From")
  data[uniprot_map,
       Genes := fifelse(is.na(Genes) | trimws(Genes) == "", i.Gene_Names, Genes),
       on = .(Protein.Group = From)]
  message("Annotated missing gene symbols from UniProt mapping table.")
}

# ==============================================================================
# 4. ALIGN BIOLOGICAL SAMPLES & COLLAPSE NANOPARTICLE FRACTIONS (NPA / NPB)
# ==============================================================================
metadata[, MS_base_name := tools::file_path_sans_ext(basename(MS_file_name))]
metadata_filtered <- metadata[Condition %in% c("progressors", "non-progressors")]
valid_metadata    <- metadata_filtered[MS_base_name %in% sample_base_names]

np_counts <- valid_metadata[, .N, by = `Sample ID`]
message(sprintf("Aligned %d MS runs across %d biological samples.",
                nrow(valid_metadata), nrow(np_counts)))

cols_to_keep <- c(
  "Protein.Group", "First.Protein.Description", "Genes",
  "N.Proteotypic.Sequences", valid_metadata$MS_base_name
)
data_sub <- data[, ..cols_to_keep]

data_long <- melt(
  data_sub,
  id.vars       = c("Protein.Group", "First.Protein.Description", "Genes", "N.Proteotypic.Sequences"),
  measure.vars  = valid_metadata$MS_base_name,
  variable.name = "MS_base_name",
  value.name    = "Intensity"
)

expected_rows <- nrow(data_sub) * length(valid_metadata$MS_base_name)
if (nrow(data_long) != expected_rows) {
  stop("Wide-to-long reshape row count mismatch.")
}

mapping   <- valid_metadata[, .(`MS_base_name`, `Sample ID`)]
data_long <- merge(data_long, mapping, by = "MS_base_name")
if (any(is.na(data_long$`Sample ID`))) {
  stop("Unmapped MS runs encountered after sample alignment.")
}

# Aggregate NPA & NPB runs to biological sample level by maximum intensity;
# return NA_real_ only when both runs are missing.
max_keep_na <- function(x) {
  if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
}

data_aggregated <- data_long[
  ,
  .(Max_Intensity = max_keep_na(Intensity)),
  by = .(`Protein.Group`, `First.Protein.Description`, `Genes`, `N.Proteotypic.Sequences`, `Sample ID`)
]

# Internal arithmetic verification on first protein-sample pair (without logging sample IDs)
test_prot <- data_aggregated$Protein.Group[1]
test_samp <- data_aggregated$`Sample ID`[1]
raw_vals  <- data_long[Protein.Group == test_prot & `Sample ID` == test_samp, Intensity]
if (!isTRUE(all.equal(max_keep_na(raw_vals), data_aggregated$Max_Intensity[1]))) {
  stop("Aggregation verification failed.")
}

# ==============================================================================
# 5. RESHAPE TO BIOLOGICAL SAMPLE MATRIX & FINAL ALL-NA FILTER
# ==============================================================================
protein <- dcast(
  data_aggregated,
  Protein.Group + First.Protein.Description + Genes + N.Proteotypic.Sequences ~ `Sample ID`,
  value.var = "Max_Intensity"
)

final_intensity_cols <- colnames(protein)[5:ncol(protein)]
final_all_na_mask    <- rowSums(is.na(protein[, ..final_intensity_cols])) == length(final_intensity_cols)
if (any(final_all_na_mask)) {
  protein <- protein[!final_all_na_mask, ]
  message(sprintf("Removed %d proteins with complete missingness post-collapse.", sum(final_all_na_mask)))
}

setnames(protein, old = c("Protein.Group", "First.Protein.Description"), new = c("UniProtID", "Protein_name"))

output_file <- file.path(PROT_OUT_DIR, paste0("Intensity-protein-DIANN-", Sys.Date(), ".csv"))
fwrite(protein, output_file)
message(sprintf("Exported biological-sample protein matrix (%d proteins x %d samples) to %s",
                nrow(protein), length(final_intensity_cols), basename(output_file)))
