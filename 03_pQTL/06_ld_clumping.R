# ==============================================================================
# 03_pQTL/06_ld_clumping.R
#
# Manuscript Section:
#   Protein Quantitative Trait Loci analysis — Identification of Independent pQTL Signals
#
# Purpose:
#   Define statistically independent pQTL loci separately for each protein via
#   greedy LD-based clumping in PLINK v1.9 against the 1000 Genomes Phase 3
#   European (EUR) reference panel:
#     - cis-pQTLs:   1000 kb window, r^2 < 0.1, P < 1e-5
#     - trans-pQTLs:  250 kb window, r^2 < 0.1, P < 5e-8
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(glue)
})

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

if (!nzchar(PLINK19_BIN)) {
  stop("PLINK v1.9 executable not found. Set PLINK19_BIN in your environment.")
}

IN_FILE  <- file.path(PQTL_OUT_DIR, "PROLONG_significant_pQTLs_GRCH37.csv")
OUT_FILE <- file.path(PQTL_OUT_DIR, "PROLONG_independent_pQTLs.csv")

if (!file.exists(IN_FILE)) stop("Annotated pQTL file not found: ", IN_FILE)

# Manuscript clumping thresholds
CIS_P1_THRESH   <- 1e-5
CIS_WINDOW_KB   <- 1000L
TRANS_P1_THRESH <- 5e-8
TRANS_WINDOW_KB <- 250L
P2_SUPPORT      <- 1e-5
LD_R2           <- 0.1

data <- fread(IN_FILE)
data[, `:=`(P = as.numeric(P), BP = as.numeric(BP), CHR = as.character(CHR))]
if (!("Type" %in% names(data)) && "CisTrans" %in% names(data)) {
  data[, Type := CisTrans]
}

# Map CHR:POS study variant IDs to 1000G EUR rsIDs when needed
if (grepl(":", data$SNP[1])) {
  bim_file <- paste0(REF_1000G_EUR, ".bim")
  if (!file.exists(bim_file)) stop("1000G EUR reference .bim not found: ", bim_file)

  ref_map <- fread(bim_file, select = c(1, 2, 4), col.names = c("CHR", "RSID", "BP"))
  ref_map[, `:=`(CHR = as.character(CHR), BP = as.numeric(BP))]
  ref_map <- unique(ref_map, by = c("CHR", "BP"))

  data_mapped <- merge(data, ref_map, by = c("CHR", "BP"), all.x = FALSE)
  if (nrow(data_mapped) == 0) {
    stop("Zero variants matched 1000G EUR reference panel positions.")
  }
  data_mapped[, Original_SNP := SNP]
  data_mapped[, SNP := RSID]
  data <- data_mapped
  rm(ref_map); gc()
}

sig_prots_cis   <- data[Type == "Cis" & P < CIS_P1_THRESH, unique(PROTEIN_ID)]
sig_prots_trans <- data[Type %in% c("Trans", "Unmapped") & P < TRANS_P1_THRESH, unique(PROTEIN_ID)]
all_sig_prots   <- unique(c(sig_prots_cis, sig_prots_trans))

clump_input <- data[PROTEIN_ID %in% all_sig_prots & P < P2_SUPPORT]

run_plink_clump <- function(df, pid, p1, p2, r2, kb, label) {
  safe_pid   <- gsub("[^A-Za-z0-9]", "_", pid)
  tmp_prefix <- file.path(tempdir(), glue("clump_{label}_{safe_pid}"))
  tmp_in     <- paste0(tmp_prefix, ".txt")
  fwrite(df[, .(SNP, P)], tmp_in, sep = "\t", quote = FALSE, col.names = TRUE)

  args <- c(
    "--bfile",    shQuote(REF_1000G_EUR),
    "--clump",    shQuote(tmp_in),
    "--clump-p1", format(p1, scientific = TRUE),
    "--clump-p2", format(p2, scientific = TRUE),
    "--clump-r2", as.character(r2),
    "--clump-kb", as.character(kb),
    "--allow-no-sex",
    "--out",      shQuote(tmp_prefix)
  )
  suppressWarnings(system2(PLINK19_BIN, args, stdout = TRUE, stderr = TRUE))

  res_file  <- paste0(tmp_prefix, ".clumped")
  result_df <- NULL
  if (file.exists(res_file)) {
    raw_res <- fread(res_file, header = TRUE, fill = TRUE)
    if (nrow(raw_res) > 0 && "SNP" %in% names(raw_res)) {
      result_df <- raw_res[!is.na(SNP) & nzchar(SNP), .(SNP, P, TOTAL, SP2)]
      if (nrow(result_df) > 0) {
        result_df[, `:=`(PROTEIN_ID = pid, Clump_Params = label)]
      } else {
        result_df <- NULL
      }
    }
  }
  unlink(list.files(dirname(tmp_prefix), pattern = paste0("^", basename(tmp_prefix)), full.names = TRUE))
  result_df
}

results_list <- list()
for (pid in all_sig_prots) {
  if (pid %in% sig_prots_cis) {
    sub_cis <- clump_input[PROTEIN_ID == pid & Type == "Cis"]
    if (nrow(sub_cis) > 0) {
      res <- run_plink_clump(sub_cis, pid, CIS_P1_THRESH, P2_SUPPORT, LD_R2, CIS_WINDOW_KB, "CIS")
      if (!is.null(res)) results_list[[length(results_list) + 1L]] <- res
    }
  }
  if (pid %in% sig_prots_trans) {
    sub_trans <- clump_input[PROTEIN_ID == pid & Type %in% c("Trans", "Unmapped")]
    if (nrow(sub_trans) > 0) {
      res <- run_plink_clump(sub_trans, pid, TRANS_P1_THRESH, P2_SUPPORT, LD_R2, TRANS_WINDOW_KB, "TRANS")
      if (!is.null(res)) results_list[[length(results_list) + 1L]] <- res
    }
  }
}

if (length(results_list) > 0) {
  all_leads <- rbindlist(results_list)
  final_df  <- merge(
    data,
    all_leads[, .(PROTEIN_ID, SNP, Clump_Params, TOTAL, SP2)],
    by = c("PROTEIN_ID", "SNP")
  )
  setorder(final_df, PROTEIN_ID, Type, P)
  if ("Original_SNP" %in% names(final_df)) {
    setnames(final_df, "SNP", "SNP_rsID")
    setnames(final_df, "Original_SNP", "SNP")
  }
  fwrite(final_df, OUT_FILE)
  message(sprintf("Saved %d independent pQTL signals to %s", nrow(final_df), basename(OUT_FILE)))
} else {
  warning("No independent pQTL signals retained after clumping.")
}
