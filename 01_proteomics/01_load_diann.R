# Process raw DIA-NN protein-group matrix: remove all-NA rows and cRAP contaminants,
# map primary UniProt IDs/gene symbols, and collapse NPA/NPB nanoparticle runs by maximum intensity.

suppressPackageStartupMessages({
  library(data.table)
})

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

ensure_dir(PROT_OUT_DIR)

DIANN_PATH    <- file.path(DATA_DIR, "report.pg_matrix.tsv")
METADATA_PATH <- file.path(DATA_DIR, "Metadata-seer.csv")
UNIPROT_MAP   <- file.path(REF_DIR, "UniProt_idmapping_BLAST.tsv")

if (!file.exists(DIANN_PATH))    stop("Missing DIA-NN report matrix: ", DIANN_PATH)
if (!file.exists(METADATA_PATH)) stop("Missing sample metadata file: ", METADATA_PATH)

data     <- fread(DIANN_PATH)
metadata <- fread(METADATA_PATH)
message(sprintf("Loaded DIA-NN matrix: %d protein groups x %d columns.", nrow(data), ncol(data)))

# Drop protein groups with NA across all raw runs
intensity_cols <- colnames(data)[7:ncol(data)]
all_na_mask    <- rowSums(is.na(data[, ..intensity_cols])) == length(intensity_cols)
if (any(all_na_mask)) {
  data <- data[!all_na_mask, ]
  message(sprintf("Removed %d all-NA protein groups.", sum(all_na_mask)))
}

# Strip directory paths and extensions from MS run headers
sample_cols_raw   <- colnames(data)[7:ncol(data)]
sample_base_names <- tools::file_path_sans_ext(basename(sample_cols_raw))
if (any(is.na(sample_base_names))) stop("Header cleaning produced NA column names.")
if (anyDuplicated(sample_base_names)) {
  warning("Duplicated MS run base names detected: ", sum(duplicated(sample_base_names)))
}
setnames(data, old = sample_cols_raw, new = sample_base_names)

# Exclude cRAP contaminant entries
initial_protein_count <- nrow(data)
data <- data[!grepl("cRAP-", Protein.Group)]
message(sprintf("Removed %d cRAP contaminants (%d protein groups remaining).",
                initial_protein_count - nrow(data), nrow(data)))

# Retain primary UniProt accession and fill missing gene symbols
data[, Protein.Group := sub(";.*", "", Protein.Group)]
if (file.exists(UNIPROT_MAP)) {
  uniprot_map <- fread(UNIPROT_MAP, select = c("From", "Gene Names"))
  setnames(uniprot_map, "Gene Names", "Gene_Names")
  uniprot_map <- unique(uniprot_map, by = "From")
  data[uniprot_map,
       Genes := fifelse(is.na(Genes) | trimws(Genes) == "", i.Gene_Names, Genes),
       on = .(Protein.Group = From)]
}

# Keep study samples (non-progressors and progressors) and align MS runs
metadata[, MS_base_name := tools::file_path_sans_ext(basename(MS_file_name))]
metadata_filtered <- metadata[Condition %in% c("progressors", "non-progressors")]
valid_metadata    <- metadata_filtered[MS_base_name %in% sample_base_names]

np_counts <- valid_metadata[, .N, by = `Sample ID`]
message(sprintf("Matched %d MS runs across %d biological samples.",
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

if (nrow(data_long) != nrow(data_sub) * length(valid_metadata$MS_base_name)) {
  stop("Row count mismatch after reshaping intensity matrix.")
}

mapping   <- valid_metadata[, .(`MS_base_name`, `Sample ID`)]
data_long <- merge(data_long, mapping, by = "MS_base_name")
if (any(is.na(data_long$`Sample ID`))) stop("Unmapped MS runs after merging metadata.")

# Aggregate nanoparticle fractions (NPA and NPB) per sample by maximum intensity
max_keep_na <- function(x) {
  if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
}

data_aggregated <- data_long[
  ,
  .(Max_Intensity = max_keep_na(Intensity)),
  by = .(`Protein.Group`, `First.Protein.Description`, `Genes`, `N.Proteotypic.Sequences`, `Sample ID`)
]

test_prot <- data_aggregated$Protein.Group[1]
test_samp <- data_aggregated$`Sample ID`[1]
raw_vals  <- data_long[Protein.Group == test_prot & `Sample ID` == test_samp, Intensity]
if (!isTRUE(all.equal(max_keep_na(raw_vals), data_aggregated$Max_Intensity[1]))) {
  stop("Replicate aggregation check failed.")
}

protein <- dcast(
  data_aggregated,
  Protein.Group + First.Protein.Description + Genes + N.Proteotypic.Sequences ~ `Sample ID`,
  value.var = "Max_Intensity"
)

# Remove proteins missing across all collapsed biological samples
final_intensity_cols <- colnames(protein)[5:ncol(protein)]
final_all_na_mask    <- rowSums(is.na(protein[, ..final_intensity_cols])) == length(final_intensity_cols)
if (any(final_all_na_mask)) {
  protein <- protein[!final_all_na_mask, ]
}

setnames(protein, old = c("Protein.Group", "First.Protein.Description"), new = c("UniProtID", "Protein_name"))

output_file <- file.path(PROT_OUT_DIR, paste0("Intensity-protein-DIANN-", Sys.Date(), ".csv"))
fwrite(protein, output_file)
message(sprintf("Saved collapsed matrix (%d proteins x %d samples): %s",
                nrow(protein), length(final_intensity_cols), basename(output_file)))
