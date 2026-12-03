# ==============================================================================
# 05_mendelian_randomization/02_select_and_clump_instruments.R
#
# Manuscript Section:
#   Mendelian Randomization
#
# Purpose:
#   Construct independent cis-pQTL genetic instruments for each protein:
#     1. Retain cis-acting variants within +/- 1 Mb of the encoding gene body
#        at genome-wide significance (P < 5e-8) with F-statistic = (beta/SE)^2 >= 10.
#     2. Exclude immunoglobulin genes (`IGH|IGK|IGL`) and the HLA region
#        (chr6: 28.4 - 33.4 Mb, plus `^HLA` genes).
#     3. Perform LD clumping against the 1000 Genomes EUR reference panel via
#        PLINK v1.9 and `ieugwasr::ld_clump_local` (r^2 < 0.001, 10 Mb window),
#        with a physical distance pruning fallback (+/- 1 Mb).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ieugwasr)
})

setDTthreads(0)

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

PRUNED_DIR <- file.path(MR_OUT_DIR, "Pruned_Instruments")
QC_FILE    <- file.path(MR_OUT_DIR, "LD_Pruning_QC.csv")
ensure_dir(PRUNED_DIR)

PVAL_THRESHOLD <- 5e-8
F_STAT_MIN     <- 10
CLUMP_KB       <- 10000L
CLUMP_R2       <- 0.001
PRUNE_KB       <- 1000L

file_37 <- file.path(PQTL_OUT_DIR, "PROLONG_significant_pQTLs_GRCH37.csv")
file_38 <- file.path(MR_OUT_DIR,   "PROLONG_significant_pQTLs_GRCh38.csv")
bim_path <- paste0(REF_1000G_EUR, ".bim")

if (!file.exists(file_37))  stop("Missing GRCh37 pQTL file: ", file_37)
if (!file.exists(file_38))  stop("Missing GRCh38 pQTL file: ", file_38)
if (!file.exists(bim_path)) stop("Missing 1000G EUR reference .bim file: ", bim_path)

prolong_37 <- fread(file_37)
prolong_38 <- fread(file_38)

# 1. Cis-pQTL, immunoglobulin, and HLA (chr6: 28.4 - 33.4 Mb) exclusions
prolong_37[, CHR_clean := sub("^chr", "", as.character(CHR), ignore.case = TRUE)]
prolong_37 <- prolong_37[CisTrans == "Cis"]
prolong_37 <- prolong_37[!grepl("IGH|IGK|IGL|^HLA", Gene, ignore.case = TRUE)]
prolong_37 <- prolong_37[!(CHR_clean == "6" & BP >= 28400000L & BP <= 33400000L)]
prolong_37[, Original_GRCh37 := paste(CHR_clean, BP, A1, OMITTED, sep = ":")]

prolong_38_sel <- prolong_38[, .(
  PROTEIN_ID,
  Original_GRCh37,
  CHR_GRCh38 = as.character(CHR),
  BP_GRCh38  = as.integer(BP),
  REF_GRCh38 = REF,
  ALT_GRCh38 = ALT
)]

prolong <- merge(prolong_37, prolong_38_sel, by = c("PROTEIN_ID", "Original_GRCh37"), all.x = FALSE)
prolong[, `:=`(
  CHR_GRCh37     = CHR_clean,
  BP_GRCh37      = as.integer(BP),
  REF_GRCh37     = REF,
  ALT_GRCh37     = ALT,
  CHR_POS_GRCh37 = paste0(CHR_clean, ":", as.integer(BP)),
  F_Stat         = (BETA / SE)^2
)]

# Discard weak instruments (F < 10) and non-GW-significant variants
prolong <- prolong[!is.na(BETA) & !is.na(SE) & SE > 0 & F_Stat >= F_STAT_MIN & P < PVAL_THRESHOLD]

bim <- fread(bim_path, header = FALSE, select = c(1L, 2L, 4L),
             col.names = c("BIM_CHR", "rsid", "BIM_BP"))
bim[, CHR_POS_GRCh37 := paste0(BIM_CHR, ":", BIM_BP)]
bim <- bim[grepl("^rs", rsid)]
rsid_map <- unique(bim[, .(CHR_POS_GRCh37, rsid)], by = "CHR_POS_GRCh37")

prolong <- merge(prolong, rsid_map, by = "CHR_POS_GRCh37", all.x = TRUE)
setnames(prolong, "rsid", "Original_GRCh37_rsid")
rm(bim, rsid_map, prolong_37, prolong_38, prolong_38_sel); gc(verbose = FALSE)

# Physical distance fallback pruner (+/- 1 Mb)
distance_prune <- function(d, kb = PRUNE_KB) {
  if (nrow(d) <= 1L) return(d)
  setorder(d, P)
  kept_idx <- integer(0)
  kept_chr <- character(0)
  kept_bp  <- integer(0)
  win_bp   <- kb * 1000L
  for (i in seq_len(nrow(d))) {
    chr_i <- as.character(d$CHR_GRCh37[i])
    bp_i  <- as.integer(d$BP_GRCh37[i])
    same  <- which(kept_chr == chr_i)
    if (length(same) == 0L || !any(abs(kept_bp[same] - bp_i) <= win_bp)) {
      kept_idx <- c(kept_idx, i)
      kept_chr <- c(kept_chr, chr_i)
      kept_bp  <- c(kept_bp, bp_i)
    }
  }
  d[kept_idx]
}

keep_cols <- intersect(c(
  "PROTEIN_ID", "Gene", "Original_GRCh37_rsid",
  "CHR_GRCh37", "BP_GRCh37", "REF_GRCh37", "ALT_GRCh37",
  "CHR_GRCh38", "BP_GRCh38", "REF_GRCh38", "ALT_GRCh38",
  "A1", "OMITTED", "A1_FREQ", "BETA", "SE", "P", "MAF", "F_Stat",
  "Protein_Name_Full", "Proteomics_log2FC", "Proteomics_Pvalue",
  "Proteomics_FDR", "Proteomics_N", "CisTrans"
), names(prolong))

proteins <- unique(prolong$PROTEIN_ID)
qc_rows  <- list()

for (prot in proteins) {
  d_sig       <- prolong[PROTEIN_ID == prot]
  d_with_rsid <- d_sig[!is.na(Original_GRCh37_rsid) & nzchar(Original_GRCh37_rsid)]
  pruned      <- NULL
  method_used <- NA_character_

  if (nrow(d_with_rsid) >= 1L && nzchar(PLINK19_BIN)) {
    clump_dat <- data.frame(
      rsid = d_with_rsid$Original_GRCh37_rsid,
      pval = d_with_rsid$P,
      id   = d_with_rsid$PROTEIN_ID,
      stringsAsFactors = FALSE
    )
    pruned_rsids <- tryCatch({
      res <- ieugwasr::ld_clump_local(
        dat       = clump_dat,
        clump_kb  = CLUMP_KB,
        clump_r2  = CLUMP_R2,
        clump_p   = PVAL_THRESHOLD,
        bfile     = REF_1000G_EUR,
        plink_bin = PLINK19_BIN
      )
      res$rsid
    }, error = function(e) NULL)

    if (!is.null(pruned_rsids) && length(pruned_rsids) > 0L) {
      pruned      <- d_with_rsid[Original_GRCh37_rsid %in% pruned_rsids]
      method_used <- "Local_1000G_EUR"
    }
  }

  if (is.null(pruned) || nrow(pruned) == 0L) {
    pruned      <- distance_prune(d_sig, kb = PRUNE_KB)
    method_used <- "Fallback_distance_1Mb"
  }

  fwrite(pruned[, ..keep_cols], file.path(PRUNED_DIR, paste0(prot, "_pruned.csv")))
  qc_rows[[length(qc_rows) + 1L]] <- data.table(
    PROTEIN_ID  = prot,
    Gene        = d_sig$Gene[1],
    N_GW_Sig    = nrow(d_sig),
    N_With_rsID = nrow(d_with_rsid),
    Method      = method_used,
    N_Pruned    = nrow(pruned)
  )
}

fwrite(rbindlist(qc_rows, fill = TRUE), QC_FILE)
message(sprintf("Clumped cis-pQTL instruments for %d proteins (%s).", length(proteins), basename(QC_FILE)))
