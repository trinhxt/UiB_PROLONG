# ==============================================================================
# 03_pQTL/04_map_protein_to_genes_GRCh37.R
#
# Manuscript Section:
#   Protein Quantitative Trait Loci analysis — Protein-Gene Mapping and Genomic Annotation
#
# Purpose:
#   Map UniProt protein identifiers to canonical Ensembl GRCh37 gene-body
#   coordinates (transcription start to transcription end) using `biomaRt`:
#     1. Hierarchical lookup prioritizing UniProt Swiss-Prot accessions,
#        followed by TrEMBL accessions (with isoform suffix stripping), and
#        HGNC symbol / external synonym rescue.
#     2. Strict One-to-One Locus Rule: proteins mapping to multiple chromosomes
#        or multiple Ensembl Gene IDs are excluded from cis classification and
#        retained as `unmapped` to prevent paralog-driven cis artifacts.
# ==============================================================================

suppressPackageStartupMessages({
  library(biomaRt)
  library(data.table)
  library(dplyr)
  library(stringr)
})

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

ensure_dir(PQTL_OUT_DIR)

with_retries <- function(expr_func, max_retries = 25L, wait_seconds = 30) {
  for (attempt in seq_len(max_retries)) {
    res <- tryCatch(expr_func(), error = function(e) e)
    if (!inherits(res, "error")) return(res)
    if (attempt < max_retries) {
      message(sprintf("Ensembl biomaRt retry %d/%d after error: %s",
                      attempt, max_retries, conditionMessage(res)))
      Sys.sleep(wait_seconds)
    } else {
      stop("Ensembl biomaRt query failed after ", max_retries, " attempts: ", conditionMessage(res))
    }
  }
}

uniprot_file <- file.path(REF_DIR, "UniProt_idmapping_BLAST.tsv")
if (!file.exists(uniprot_file)) stop("Missing UniProt mapping file: ", uniprot_file)

protein_data <- fread(uniprot_file)
if ("From" %in% names(protein_data))          setnames(protein_data, "From", "Protein_ID")
if ("Protein names" %in% names(protein_data)) setnames(protein_data, "Protein names", "Protein_Name_Full")
if ("Reviewed" %in% names(protein_data))      setnames(protein_data, "Reviewed", "UniProt_reviewed")
if (!"Gene" %in% names(protein_data)) {
  if ("Gene Names" %in% names(protein_data)) setnames(protein_data, "Gene Names", "Gene_Name_UniProt")
  if ("Gene_Name_UniProt" %in% names(protein_data)) {
    protein_data[, Gene := stringr::word(Gene_Name_UniProt, 1)]
  }
}

# Strip UniProt isoform suffixes (e.g., P12345-2 -> P12345) for accession queries
protein_data[, Canonical_Accession := sub("-[0-9]+$", "", Protein_ID)]

ensembl <- with_retries(function() {
  useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl", GRCh = 37)
})

valid_chrs <- c(as.character(1:22), "X", "Y", "MT")

enforce_one_locus <- function(df, key_col, source_label) {
  if (is.null(df) || nrow(df) == 0) return(data.table())
  dt <- as.data.table(df)[chromosome_name %in% valid_chrs]
  if (nrow(dt) == 0) return(data.table())
  dt %>%
    group_by(.data[[key_col]]) %>%
    summarise(
      n_chrs          = n_distinct(chromosome_name, na.rm = TRUE),
      n_genes         = n_distinct(ensembl_gene_id, na.rm = TRUE),
      Ensembl_Gene_ID = first(ensembl_gene_id),
      Gene_Chr        = as.character(first(chromosome_name)),
      Gene_Start      = as.integer(min(start_position, na.rm = TRUE)),
      Gene_End        = as.integer(max(end_position, na.rm = TRUE)),
      .groups         = "drop"
    ) %>%
    filter(n_chrs == 1L & n_genes == 1L) %>%
    transmute(
      Query_Key       = .data[[key_col]],
      Ensembl_Gene_ID = Ensembl_Gene_ID,
      Gene_Chr        = Gene_Chr,
      Gene_Start      = Gene_Start,
      Gene_End        = Gene_End,
      Mapping_Source  = source_label
    ) %>%
    as.data.table()
}

# ==============================================================================
# HIERARCHICAL MAPPING:
#   Pass 1: UniProt Swiss-Prot accession (uniprotswissprot)
#   Pass 2: UniProt TrEMBL accession     (uniprotsptrembl)
#   Pass 3: Official HGNC symbol         (hgnc_symbol)
#   Pass 4: Ensembl external synonym     (external_synonym)
# ==============================================================================
all_accs <- unique(na.omit(protein_data$Canonical_Accession))
all_accs <- all_accs[nzchar(all_accs)]

res_sp <- with_retries(function() {
  getBM(
    attributes = c("uniprotswissprot", "chromosome_name", "start_position", "end_position", "ensembl_gene_id"),
    filters    = "uniprotswissprot",
    values     = all_accs,
    mart       = ensembl
  )
})
map_sp <- enforce_one_locus(res_sp, "uniprotswissprot", "UniProt_SwissProt")

unmatched_accs <- setdiff(all_accs, unique(res_sp$uniprotswissprot))
map_tr <- data.table()
if (length(unmatched_accs) > 0) {
  res_tr <- with_retries(function() {
    getBM(
      attributes = c("uniprotsptrembl", "chromosome_name", "start_position", "end_position", "ensembl_gene_id"),
      filters    = "uniprotsptrembl",
      values     = unmatched_accs,
      mart       = ensembl
    )
  })
  map_tr <- enforce_one_locus(res_tr, "uniprotsptrembl", "UniProt_TrEMBL")
}

map_acc <- rbind(map_sp, map_tr, fill = TRUE)
map_acc <- unique(map_acc, by = "Query_Key")

mapped_dt <- merge(
  protein_data,
  map_acc,
  by.x = "Canonical_Accession", by.y = "Query_Key", all.x = TRUE
)

# Gene-symbol & synonym rescue for remaining unmapped entries without multi-locus hits
attempted_accs <- unique(c(res_sp$uniprotswissprot, if (exists("res_tr")) res_tr$uniprotsptrembl else character(0)))
rescue_genes <- unique(na.omit(mapped_dt[is.na(Gene_Chr) & !(Canonical_Accession %in% attempted_accs), Gene]))
rescue_genes <- rescue_genes[nzchar(rescue_genes)]

if (length(rescue_genes) > 0) {
  res_hgnc <- with_retries(function() {
    getBM(
      attributes = c("hgnc_symbol", "chromosome_name", "start_position", "end_position", "ensembl_gene_id"),
      filters    = "hgnc_symbol",
      values     = rescue_genes,
      mart       = ensembl
    )
  })
  map_hgnc <- enforce_one_locus(res_hgnc, "hgnc_symbol", "HGNC_Symbol_Rescue")

  unmatched_genes <- setdiff(rescue_genes, unique(res_hgnc$hgnc_symbol))
  map_syn <- data.table()
  if (length(unmatched_genes) > 0) {
    res_syn <- with_retries(function() {
      getBM(
        attributes = c("external_synonym", "chromosome_name", "start_position", "end_position", "ensembl_gene_id"),
        filters    = "external_synonym",
        values     = unmatched_genes,
        mart       = ensembl
      )
    })
    map_syn <- enforce_one_locus(res_syn, "external_synonym", "Synonym_Rescue")
  }

  map_gene_rescue <- unique(rbind(map_hgnc, map_syn, fill = TRUE), by = "Query_Key")
  if (nrow(map_gene_rescue) > 0) {
    mapped_dt[
      is.na(Gene_Chr) & !(Canonical_Accession %in% attempted_accs),
      c("Ensembl_Gene_ID", "Gene_Chr", "Gene_Start", "Gene_End", "Mapping_Source") := {
        m <- map_gene_rescue[match(Gene, Query_Key)]
        list(m$Ensembl_Gene_ID, m$Gene_Chr, m$Gene_Start, m$Gene_End, m$Mapping_Source)
      }
    ]
  }
}

mapped_dt[is.na(Gene_Chr), Mapping_Source := "unmapped"]

cols_keep <- intersect(
  c("Protein_ID", "UniProt_reviewed", "Protein_Name_Full", "Length",
    "Gene", "Ensembl_Gene_ID", "Gene_Chr", "Gene_Start", "Gene_End", "Mapping_Source"),
  names(mapped_dt)
)
out_all  <- mapped_dt[, ..cols_keep]
out_file <- file.path(PQTL_OUT_DIR, "protein_gene_locations.csv")
fwrite(out_all, out_file)

message(sprintf("Mapped %d / %d proteins to unique GRCh37 coordinates (%s).",
                sum(!is.na(out_all$Gene_Chr)), nrow(out_all), basename(out_file)))
