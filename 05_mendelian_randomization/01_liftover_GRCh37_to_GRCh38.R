# ==============================================================================
# 05_mendelian_randomization/01_liftover_GRCh37_to_GRCh38.R
#
# Manuscript Section:
#   Mendelian Randomization
#
# Purpose:
#   Map PROLONG pQTL genomic coordinates from GRCh37 (hg19) to GRCh38 (hg38)
#   using `rtracklayer::liftOver`, preserve an immutable `Original_GRCh37`
#   identifier (`CHR:BP:A1:OMITTED`) for 1000G EUR GRCh37 LD clumping, and
#   update Ensembl GRCh38 gene-body coordinates under the strict one-locus rule.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(biomaRt)
  library(dplyr)
})

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

ensure_dir(MR_OUT_DIR)

with_retries <- function(expr_func, max_retries = 25L, wait_seconds = 30) {
  for (attempt in seq_len(max_retries)) {
    res <- tryCatch(expr_func(), error = function(e) e)
    if (!inherits(res, "error")) return(res)
    if (attempt < max_retries) {
      Sys.sleep(wait_seconds)
    } else {
      stop("Ensembl biomaRt query failed after ", max_retries, " attempts: ", conditionMessage(res))
    }
  }
}

in_file <- file.path(PQTL_OUT_DIR, "PROLONG_significant_pQTLs_GRCH37.csv")
if (!file.exists(in_file)) stop("Missing GRCh37 pQTL file: ", in_file)
if (!file.exists(CHAIN_HG19_TO_HG38)) {
  stop("Missing UCSC liftover chain file (hg19ToHg38.over.chain): ", CHAIN_HG19_TO_HG38)
}

pqtl_37 <- fread(in_file)
if ("SNP" %in% names(pqtl_37) && !("ID" %in% names(pqtl_37))) {
  setnames(pqtl_37, "SNP", "ID")
}

pqtl_37[, Original_GRCh37 := paste(CHR, BP, A1, OMITTED, sep = ":")]
pqtl_37[, UCSC_CHR := paste0("chr", CHR)]

chain       <- import.chain(CHAIN_HG19_TO_HG38)
unique_snps <- unique(pqtl_37[, .(UCSC_CHR, BP, ID)])
gr_37       <- GRanges(
  seqnames = unique_snps$UCSC_CHR,
  ranges   = IRanges(start = unique_snps$BP, end = unique_snps$BP),
  ID       = unique_snps$ID
)

gr_38_df <- as.data.table(as.data.frame(unlist(liftOver(gr_37, chain))))
gr_38_df <- gr_38_df[!duplicated(ID)]

pqtl_38 <- merge(pqtl_37, gr_38_df[, .(ID, seqnames, start)], by = "ID", all.x = TRUE)
setnames(pqtl_38, c("seqnames", "start"), c("CHR_GRCh38", "BP_GRCh38"))
pqtl_38[, CHR_GRCh38 := sub("^chr", "", as.character(CHR_GRCh38), ignore.case = TRUE)]
pqtl_38 <- pqtl_38[!is.na(BP_GRCh38)]
pqtl_38[, ID_GRCh38 := paste0(CHR_GRCh38, ":", BP_GRCh38)]

pqtl_38[, c("CHR", "BP", "ID", "UCSC_CHR") := NULL]
setnames(pqtl_38, c("CHR_GRCh38", "BP_GRCh38", "ID_GRCh38"), c("CHR", "BP", "ID"))

ensembl <- with_retries(function() {
  useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl")
})

genes_to_lookup <- unique(na.omit(pqtl_38$Gene))
genes_to_lookup <- genes_to_lookup[nzchar(genes_to_lookup)]

res_gene <- with_retries(function() {
  getBM(
    attributes = c("hgnc_symbol", "chromosome_name", "start_position", "end_position", "ensembl_gene_id"),
    filters    = "hgnc_symbol",
    values     = genes_to_lookup,
    mart       = ensembl
  )
})

valid_chrs <- c(as.character(1:22), "X", "Y", "MT")
dt_valid <- as.data.table(res_gene)[chromosome_name %in% valid_chrs] %>%
  group_by(hgnc_symbol) %>%
  summarise(
    n_chrs         = n_distinct(chromosome_name, na.rm = TRUE),
    n_genes        = n_distinct(ensembl_gene_id, na.rm = TRUE),
    Gene_Chr_new   = as.character(first(chromosome_name)),
    Gene_Start_new = as.integer(min(start_position, na.rm = TRUE)),
    Gene_End_new   = as.integer(max(end_position, na.rm = TRUE)),
    .groups        = "drop"
  ) %>%
  filter(n_chrs == 1L & n_genes == 1L) %>%
  select(hgnc_symbol, Gene_Chr_new, Gene_Start_new, Gene_End_new) %>%
  as.data.table()

pqtl_38 <- merge(pqtl_38, dt_valid, by.x = "Gene", by.y = "hgnc_symbol", all.x = TRUE)
pqtl_38[, `:=`(Gene_Chr = Gene_Chr_new, Gene_Start = Gene_Start_new, Gene_End = Gene_End_new)]
pqtl_38[, c("Gene_Chr_new", "Gene_Start_new", "Gene_End_new") := NULL]

CIS_WINDOW <- 1000000L
same_chr   <- !is.na(pqtl_38$Gene_Chr) & !is.na(pqtl_38$CHR) & (pqtl_38$Gene_Chr == pqtl_38$CHR)

pqtl_38[, Distance_to_Gene := NA_real_]
pqtl_38[same_chr & BP >= Gene_Start & BP <= Gene_End, Distance_to_Gene := 0]
pqtl_38[same_chr & BP < Gene_Start,                   Distance_to_Gene := Gene_Start - BP]
pqtl_38[same_chr & BP > Gene_End,                     Distance_to_Gene := BP - Gene_End]

pqtl_38[, CisTrans := fcase(
  is.na(Gene_Start), "Unmapped",
  same_chr & Distance_to_Gene <= CIS_WINDOW, "Cis",
  default = "Trans"
)]

setorder(pqtl_38, P)
out_file <- file.path(MR_OUT_DIR, "PROLONG_significant_pQTLs_GRCh38.csv")
fwrite(pqtl_38, out_file)
message("Saved lifted GRCh38 pQTL table to: ", basename(out_file))
