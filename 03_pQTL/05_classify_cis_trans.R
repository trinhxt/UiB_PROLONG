# ==============================================================================
# 03_pQTL/05_classify_cis_trans.R
#
# Manuscript Section:
#   Protein Quantitative Trait Loci analysis — Protein-Gene Mapping and Genomic Annotation
#
# Purpose:
#   Classify candidate pQTL associations (P < 1e-5) relative to Ensembl GRCh37
#   gene-body coordinates (transcription start to transcription end):
#     - cis-pQTL:   same chromosome and within +/- 1 Mb of [Gene_Start, Gene_End]
#     - trans-pQTL: different chromosome or > 1 Mb from gene body
#     - unmapped:   protein lacks unique one-to-one genomic coordinates
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
})

setDTthreads(0)

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

gwas_file <- file.path(PQTL_OUT_DIR, "PROLONG_Abundance_filtered.txt.gz")
map_file  <- file.path(PQTL_OUT_DIR, "protein_gene_locations.csv")

if (!file.exists(gwas_file)) stop("Merged pQTL file not found: ", gwas_file)
if (!file.exists(map_file))  stop("Protein-gene coordinate map not found: ", map_file)

pqtl_data <- fread(gwas_file)
gene_map  <- fread(map_file)

header   <- names(pqtl_data)
col_chr  <- grep("CHROM",   header, value = TRUE, ignore.case = TRUE)[1]
col_pos  <- grep("^POS$",   header, value = TRUE, ignore.case = TRUE)[1]
col_id   <- grep("^ID$",    header, value = TRUE, ignore.case = TRUE)[1]
col_p    <- grep("^P$",     header, value = TRUE, ignore.case = TRUE)[1]
col_prot <- grep("PROTEIN", header, value = TRUE, ignore.case = TRUE)[1]

setnames(pqtl_data, old = c(col_chr, col_pos, col_id, col_p, col_prot),
         new = c("CHR", "BP", "SNP", "P", "PROTEIN_ID"))

pqtl_data[, P := as.numeric(P)]
pqtl_data <- pqtl_data[!is.na(P) & P < 1e-5]
pqtl_data[, MAF := fifelse(A1_FREQ <= 0.5, A1_FREQ, 1 - A1_FREQ)]

if ("Protein_ID" %in% names(gene_map)) setnames(gene_map, "Protein_ID", "PROTEIN_ID")
gene_map <- unique(gene_map, by = "PROTEIN_ID")

clean_chr <- function(x) {
  x <- gsub("^chr", "", as.character(x), ignore.case = TRUE)
  x[x == "23"] <- "X"
  x[x == "24"] <- "Y"
  x[x %in% c("26", "M")] <- "MT"
  x[x %in% c("0", "25", "", "NA", ".")] <- NA_character_
  x
}

pqtl_data[, CHR := clean_chr(CHR)]
gene_map[, Gene_Chr := clean_chr(Gene_Chr)]

cols_to_add <- intersect(
  c("PROTEIN_ID", "UniProt_reviewed", "Protein_Name_Full", "Gene",
    "Ensembl_Gene_ID", "Gene_Chr", "Gene_Start", "Gene_End", "Mapping_Source"),
  names(gene_map)
)
pqtl_data <- merge(pqtl_data, gene_map[, ..cols_to_add], by = "PROTEIN_ID", all.x = TRUE)

# Optionally attach global proteomics summary stats (aggregate-only columns)
dep_files <- list.files(PROT_OUT_DIR, pattern = "^DEPs_GLOBAL_.*\\.xlsx$", full.names = TRUE)
if (length(dep_files) > 0) {
  dep_dt <- as.data.table(read.xlsx(sort(dep_files, decreasing = TRUE)[1], sheet = "All_Cohorts_LIMMA"))
  if ("UniProtID" %in% names(dep_dt)) setnames(dep_dt, "UniProtID", "PROTEIN_ID")
  dep_sub <- dep_dt[, .(
    PROTEIN_ID,
    Proteomics_log2FC = LIMMA_logFC,
    Proteomics_Pvalue = LIMMA_P.Value,
    Proteomics_FDR    = LIMMA_FDR,
    Proteomics_N      = N_all
  )]
  pqtl_data <- merge(pqtl_data, dep_sub, by = "PROTEIN_ID", all.x = TRUE)
}

CIS_WINDOW <- 1000000L
pqtl_data[, `:=`(
  BP         = as.numeric(BP),
  Gene_Start = as.numeric(Gene_Start),
  Gene_End   = as.numeric(Gene_End)
)]

pqtl_data[, Distance_to_Gene := fcase(
  is.na(CHR) | is.na(Gene_Chr) | CHR != Gene_Chr, NA_real_,
  BP < Gene_Start, Gene_Start - BP,
  BP > Gene_End,   BP - Gene_End,
  default = 0
)]

pqtl_data[, CisTrans := fcase(
  is.na(CHR) | is.na(Gene_Chr) | is.na(Gene_Start) | is.na(Gene_End), "Unmapped",
  (CHR == Gene_Chr) & (BP >= (Gene_Start - CIS_WINDOW)) & (BP <= (Gene_End + CIS_WINDOW)), "Cis",
  default = "Trans"
)]

# Alias `Type` alongside `CisTrans` for compatibility with downstream clumping & MR
pqtl_data[, Type := CisTrans]
setorder(pqtl_data, P)

out_sig <- file.path(PQTL_OUT_DIR, "PROLONG_significant_pQTLs_GRCH37.csv")
fwrite(pqtl_data, out_sig)

message("Cis/Trans classification summary:")
print(pqtl_data[, .N, by = CisTrans])
message("Saved annotated pQTL summary statistics to: ", basename(out_sig))
