# ==============================================================================
# 05_mendelian_randomization/03b_run_MR_tissue_eQTL.R
#
# Manuscript Section:
#   Mendelian Randomization
#
# Purpose:
#   Two-sample Mendelian Randomization merging PROLONG cis-pQTL exposure
#   instruments with tissue-specific eQTL summary statistics based on outcome
#   genome build:
#     - GTEx v8 tissues (GRCh38, Tabix-indexed)
#     - Brotman et al., 2025 Adipose meta-analysis (GRCh37)
#     - Broadaway et al., 2024 Liver meta-analysis (GRCh37)
#     - Susztak / Liu et al., 2025 Kidney Glomeruli (N = 522) & Tubule (N = 613) (GRCh37)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(MRPRESSO)
  library(GenomicRanges)
  library(Rsamtools)
})

setDTthreads(0)

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

PRUNED_DIR  <- file.path(MR_OUT_DIR, "Pruned_Instruments")
EQTL_MR_OUT <- file.path(MR_OUT_DIR, "eQTL_MR")
MASTER_OUT  <- file.path(EQTL_MR_OUT, "MR_eQTL_Master_Summary.csv")
ensure_dir(EQTL_MR_OUT)

PVAL_THRESHOLD <- 5e-8
F_STAT_MIN     <- 10

complement <- function(alleles) chartr("ACGT", "TGCA", alleles)

build_mr_input <- function(d, prot, trait) {
  exp_df <- data.frame(
    SNP = d$Original_GRCh37_rsid, beta.exposure = d$BETA, se.exposure = d$SE,
    effect_allele.exposure = d$A1, other_allele.exposure = d$OMITTED,
    eaf.exposure = d$MAF, pval.exposure = d$P,
    exposure = prot, id.exposure = prot, mr_keep.exposure = TRUE,
    stringsAsFactors = FALSE
  )
  out_df <- data.frame(
    SNP = d$Original_GRCh37_rsid, beta.outcome = d$beta_outcome, se.outcome = d$se_outcome,
    effect_allele.outcome = d$alt_aligned, other_allele.outcome = d$ref_aligned,
    eaf.outcome = d$af_outcome, pval.outcome = d$pval_outcome,
    outcome = trait, id.outcome = trait, mr_keep.outcome = TRUE,
    stringsAsFactors = FALSE
  )
  dat <- tryCatch(harmonise_data(exp_df, out_df, action = 1), error = function(e) NULL)
  if (!is.null(dat)) dat <- dat[dat$mr_keep == TRUE, ]
  dat
}

extract_method_row <- function(mr_dt, key) {
  r <- mr_dt[grepl(key, method, ignore.case = TRUE)]
  if (nrow(r) == 0) return(list(b = NA_real_, se = NA_real_, p = NA_real_))
  r <- r[1]
  list(b = r$b, se = r$se, p = r$pval)
}

# 1. Load strong clumped cis-pQTL exposure instruments
pruned_files   <- list.files(PRUNED_DIR, pattern = "_pruned\\.csv$", full.names = TRUE)
proteins       <- sub("_pruned\\.csv$", "", basename(pruned_files))
exposure_cache <- list()

for (i in seq_along(pruned_files)) {
  d <- fread(pruned_files[i])
  if (nrow(d) == 0) next
  d[, F_Stat := (BETA / SE)^2]
  d <- d[F_Stat >= F_STAT_MIN & P < PVAL_THRESHOLD]
  if (nrow(d) == 0) next
  d[, `:=`(
    A1         = toupper(A1),
    OMITTED    = toupper(OMITTED),
    CHR_GRCh37 = sub("^chr", "", as.character(CHR_GRCh37), ignore.case = TRUE),
    CHR_GRCh38 = sub("^chr", "", as.character(CHR_GRCh38), ignore.case = TRUE),
    BP_GRCh37  = as.integer(BP_GRCh37),
    BP_GRCh38  = as.integer(BP_GRCh38)
  )]
  exposure_cache[[proteins[i]]] <- d
}
if (length(exposure_cache) == 0) stop("No strong clumped exposure instruments found in ", PRUNED_DIR)
all_exposures <- rbindlist(exposure_cache, idcol = "Protein")

# 2. Configure tissue eQTL datasets
eqtl_datasets <- list(
  list(name = "Adipose_Brotman2025",      type = "Brotman",   dir = file.path(EQTL_PUBLIC_DIR, "Brotman2025", "Adipose_tissue_marginal_byChr_AllAncestry")),
  list(name = "Liver_Broadaway2024",      type = "Broadaway", dir = file.path(EQTL_PUBLIC_DIR, "Broadaway2024", "Liver_eQTL")),
  list(name = "Kidney_Glomeruli_Susztak", type = "Susztak",   dir = file.path(EQTL_PUBLIC_DIR, "Susztak"),
       file = "Kidney_ASE_RASQUAL_522_Glomeruli_Significant_Associations.txt.gz", n_samples = 522L),
  list(name = "Kidney_Tubule_Susztak",    type = "Susztak",   dir = file.path(EQTL_PUBLIC_DIR, "Susztak"),
       file = "Kidney_ASE_RASQUAL_613_Tubule_Significant_Associations.txt.gz",    n_samples = 613L)
)

gtex_dir <- file.path(EQTL_PUBLIC_DIR, "GTEx")
if (dir.exists(gtex_dir)) {
  for (f in list.files(gtex_dir, pattern = "\\.tsv\\.gz$")) {
    eqtl_datasets[[length(eqtl_datasets) + 1L]] <- list(
      name = paste0("GTEx_", sub("\\.tsv\\.gz$", "", f)),
      type = "GTEx",
      dir  = gtex_dir,
      file = f
    )
  }
}

# 3. Evaluate MR across eQTL outcomes
master_results <- list()

for (ds in eqtl_datasets) {
  outcome_dt <- NULL

  if (ds$type == "Brotman" && dir.exists(ds$dir)) {
    matches <- list()
    for (chr in unique(all_exposures$CHR_GRCh37)) {
      f_chr <- file.path(ds$dir, paste0("AllAncestry_marginal_local_eQTL_meta_chr", chr, ".txt"))
      if (!file.exists(f_chr)) next
      d_chr <- fread(f_chr)
      sub_d <- d_chr[pos %in% all_exposures[CHR_GRCh37 == chr, BP_GRCh37]]
      if (nrow(sub_d) > 0) matches[[length(matches) + 1L]] <- sub_d
      rm(d_chr); gc(verbose = FALSE)
    }
    if (length(matches) > 0) {
      raw <- rbindlist(matches)
      outcome_dt <- raw[, .(
        chrom = as.character(chr), pos = as.integer(pos),
        ref = toupper(as.character(ref)), alt = toupper(as.character(alt)),
        beta = as.numeric(beta), se = as.numeric(se), pval = as.numeric(pval),
        af = NA_real_, gene_id = sub("\\..*$", "", ENSG), gene_symbol = gene, N = N
      )]
    }
  } else if (ds$type == "Broadaway" && dir.exists(ds$dir)) {
    matches <- list()
    for (chr in unique(all_exposures$CHR_GRCh37)) {
      f_chr <- file.path(ds$dir, paste0("chr", chr, "_marginal_summary_results.tsv"))
      if (!file.exists(f_chr)) next
      d_chr <- fread(f_chr)
      sub_d <- d_chr[POS %in% all_exposures[CHR_GRCh37 == chr, BP_GRCh37]]
      if (nrow(sub_d) > 0) matches[[length(matches) + 1L]] <- sub_d
      rm(d_chr); gc(verbose = FALSE)
    }
    if (length(matches) > 0) {
      raw <- rbindlist(matches)
      outcome_dt <- raw[, .(
        chrom = as.character(CHR), pos = as.integer(POS),
        ref = toupper(as.character(NEA)), alt = toupper(as.character(EA)),
        beta = as.numeric(Beta), se = as.numeric(SE), pval = as.numeric(PVAL),
        af = as.numeric(EAF), gene_id = sub("\\..*$", "", ENSG), gene_symbol = GeneSymbol, N = N
      )]
    }
  } else if (ds$type == "Susztak") {
    f_susz <- file.path(ds$dir, ds$file)
    if (file.exists(f_susz)) {
      raw   <- fread(f_susz)
      sub_d <- raw[Chromosome %in% all_exposures$CHR_GRCh37 & POS %in% all_exposures$BP_GRCh37]
      if (nrow(sub_d) > 0) {
        sub_d[, se_calc := fifelse(ChiSquare_statistic > 0, abs(Effect_size) / sqrt(ChiSquare_statistic), NA_real_)]
        outcome_dt <- sub_d[!is.na(se_calc) & se_calc > 0, .(
          chrom = as.character(Chromosome), pos = as.integer(POS),
          ref = toupper(as.character(REF)), alt = toupper(as.character(ALT)),
          beta = as.numeric(Effect_size), se = as.numeric(se_calc), pval = as.numeric(Pvalue),
          af = as.numeric(Allele_frequency), gene_id = sub("\\..*$", "", GeneID),
          gene_symbol = GeneSymbol, N = ds$n_samples
        )]
      }
    }
  } else if (ds$type == "GTEx") {
    f_gtex  <- file.path(ds$dir, ds$file)
    f_egene <- file.path(ds$dir, paste0(sub("\\.tsv\\.gz$", "", ds$file), ".v8.egenes.txt.gz"))
    if (file.exists(f_gtex) && file.exists(f_egene)) {
      gene_map <- fread(f_egene, select = c("gene_id", "gene_name"))
      gene_map[, gene_id := sub("\\..*$", "", gene_id)]
      upos <- unique(all_exposures[, .(CHR_GRCh38, BP_GRCh38)])
      gr   <- GRanges(seqnames = upos$CHR_GRCh38, ranges = IRanges(start = upos$BP_GRCh38, end = upos$BP_GRCh38))
      tbx_res <- tryCatch(scanTabix(TabixFile(f_gtex), param = gr), error = function(e) NULL)
      lines   <- unlist(tbx_res, use.names = FALSE)
      if (length(lines) > 0) {
        hdr        <- names(fread(f_gtex, nrows = 0))
        gtex_match <- fread(text = paste(lines, collapse = "\n"), header = FALSE)
        setnames(gtex_match, hdr)
        gtex_match[, gene_id := sub("\\..*$", "", gene_id)]
        gtex_match <- merge(gtex_match, gene_map, by = "gene_id", all.x = TRUE)
        outcome_dt <- gtex_match[, .(
          chrom = as.character(chromosome), pos = as.integer(position),
          ref = toupper(as.character(ref)), alt = toupper(as.character(alt)),
          beta = as.numeric(beta), se = as.numeric(se), pval = as.numeric(pvalue),
          af = as.numeric(maf), gene_id = gene_id, gene_symbol = gene_name, N = as.integer(an / 2)
        )]
      }
    }
  }

  if (is.null(outcome_dt) || nrow(outcome_dt) == 0) next

  merged <- if (ds$type == "GTEx") {
    merge(all_exposures, outcome_dt, by.x = c("CHR_GRCh38", "BP_GRCh38"), by.y = c("chrom", "pos"))
  } else {
    merge(all_exposures, outcome_dt, by.x = c("CHR_GRCh37", "BP_GRCh37"), by.y = c("chrom", "pos"))
  }
  if (nrow(merged) == 0) next

  unique_pairs <- unique(merged[, .(Protein, gene_id, gene_symbol, Gene)])
  for (j in seq_len(nrow(unique_pairs))) {
    pair_prot     <- unique_pairs$Protein[j]
    pair_gene_id  <- unique_pairs$gene_id[j]
    pair_gene_sym <- unique_pairs$gene_symbol[j]
    pair_exp_gene <- unique_pairs$Gene[j]
    pair_data     <- merged[Protein == pair_prot & gene_id == pair_gene_id]

    idx_match      <- pair_data$A1 == pair_data$alt & pair_data$OMITTED == pair_data$ref
    idx_flip       <- pair_data$A1 == pair_data$ref & pair_data$OMITTED == pair_data$alt & !idx_match
    idx_comp_match <- pair_data$A1 == complement(pair_data$alt) & pair_data$OMITTED == complement(pair_data$ref) & !idx_match & !idx_flip
    idx_comp_flip  <- pair_data$A1 == complement(pair_data$ref) & pair_data$OMITTED == complement(pair_data$alt) & !idx_match & !idx_flip & !idx_comp_match

    pair_data[, `:=`(
      beta_outcome = beta, se_outcome = se, af_outcome = af, pval_outcome = pval,
      alt_aligned = A1, ref_aligned = OMITTED
    )]
    pair_data[idx_flip | idx_comp_flip, `:=`(beta_outcome = -beta_outcome, af_outcome = 1 - af_outcome)]

    pair_clean <- pair_data[(idx_match | idx_flip | idx_comp_match | idx_comp_flip) &
                            !is.na(BETA) & !is.na(SE) & SE > 0 &
                            !is.na(beta_outcome) & !is.na(se_outcome) & se_outcome > 0 &
                            !is.na(Original_GRCh37_rsid)]
    if (nrow(pair_clean) == 0) next

    dat <- build_mr_input(pair_clean, pair_prot, paste0(ds$name, "_", pair_gene_sym))
    if (is.null(dat) || nrow(dat) == 0) next
    n_kept <- nrow(dat)

    meta <- list(
      Dataset             = ds$name,
      Dataset_Type        = ds$type,
      PROTEIN_ID          = pair_prot,
      Protein_Gene        = pair_exp_gene,
      Protein_Name_Full   = pair_clean$Protein_Name_Full[1],
      Outcome_Gene_ID     = pair_gene_id,
      Outcome_Gene_Symbol = pair_gene_sym,
      Is_Cis              = fifelse(toupper(pair_exp_gene) == toupper(pair_gene_sym), "YES", "NO"),
      N_Instruments       = n_kept,
      F_Stat_Mean         = round(mean(pair_clean$F_Stat, na.rm = TRUE), 2),
      F_Stat_Min          = round(min(pair_clean$F_Stat, na.rm = TRUE), 2),
      Instrument_SNPs     = paste(pair_clean$Original_GRCh37_rsid, collapse = ";")
    )

    if (n_kept == 1L) {
      b_val  <- dat$beta.outcome[1] / dat$beta.exposure[1]
      se_val <- dat$se.outcome[1] / abs(dat$beta.exposure[1])
      p_val  <- 2 * pnorm(abs(b_val / se_val), lower.tail = FALSE)
      master_results[[length(master_results) + 1L]] <- data.table(
        as.data.table(meta), Primary_Method = "Wald Ratio",
        Primary_Beta = b_val, Primary_SE = se_val, Primary_Pvalue = p_val,
        Egger_Beta = NA_real_, WMedian_Beta = NA_real_, WMode_Beta = NA_real_,
        PRESSO_Corrected_Beta = NA_real_, PRESSO_Global_Pvalue = NA_real_,
        Egger_Intercept_Pvalue = NA_real_, CochranQ_Pvalue = NA_real_,
        Pleiotropy_Flag = "N/A: single instrument"
      )
    } else if (n_kept == 2L) {
      mr_res <- tryCatch(mr(dat, method_list = c("mr_ivw_fe", "mr_weighted_median")), error = function(e) NULL)
      if (is.null(mr_res) || nrow(mr_res) == 0) next
      mr_dt <- as.data.table(mr_res)
      ivw   <- extract_method_row(mr_dt, "fixed effects")
      wm    <- extract_method_row(mr_dt, "weighted median")
      master_results[[length(master_results) + 1L]] <- data.table(
        as.data.table(meta), Primary_Method = "IVW (fixed effects)",
        Primary_Beta = ivw$b, Primary_SE = ivw$se, Primary_Pvalue = ivw$p,
        Egger_Beta = NA_real_, WMedian_Beta = wm$b, WMode_Beta = NA_real_,
        PRESSO_Corrected_Beta = NA_real_, PRESSO_Global_Pvalue = NA_real_,
        Egger_Intercept_Pvalue = NA_real_, CochranQ_Pvalue = NA_real_,
        Pleiotropy_Flag = "N/A: 2 instruments"
      )
    } else {
      methods <- c("mr_ivw_fe", "mr_ivw_mre", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode")
      mr_res  <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
      if (is.null(mr_res) || nrow(mr_res) == 0) next
      mr_dt  <- as.data.table(mr_res)
      ivw_fe <- extract_method_row(mr_dt, "fixed effects")
      ivw_re <- extract_method_row(mr_dt, "random effects")
      eg     <- extract_method_row(mr_dt, "egger")
      wm     <- extract_method_row(mr_dt, "weighted median")
      wmo    <- extract_method_row(mr_dt, "weighted mode")
      het_res <- tryCatch(mr_heterogeneity(dat), error = function(e) NULL)
      q_p <- if (!is.null(het_res) && nrow(het_res) > 0) {
        as.numeric(het_res$Q_pval[grepl("Inverse", het_res$method, ignore.case = TRUE)][1])
      } else NA_real_

      if (!is.na(q_p) && q_p < 0.05 && !is.na(ivw_re$b)) {
        pm <- "IVW (random effects)"; pb <- ivw_re$b; pse <- ivw_re$se; pp <- ivw_re$p
      } else {
        pm <- "IVW (fixed effects)";  pb <- ivw_fe$b; pse <- ivw_fe$se; pp <- ivw_fe$p
      }
      master_results[[length(master_results) + 1L]] <- data.table(
        as.data.table(meta), Primary_Method = pm,
        Primary_Beta = pb, Primary_SE = pse, Primary_Pvalue = pp,
        Egger_Beta = eg$b, WMedian_Beta = wm$b, WMode_Beta = wmo$b,
        PRESSO_Corrected_Beta = NA_real_, PRESSO_Global_Pvalue = NA_real_,
        Egger_Intercept_Pvalue = NA_real_, CochranQ_Pvalue = q_p,
        Pleiotropy_Flag = if (!is.na(q_p) && q_p < 0.05) "WARNING: Cochran Q p<0.05" else "PASS"
      )
    }
  }
}

final <- rbindlist(master_results, fill = TRUE)
if (nrow(final) == 0) stop("No eQTL MR pairs evaluated.")

final[, Bonferroni_N_Dataset           := .N, by = Dataset]
final[, Bonferroni_Threshold_Dataset   := 0.05 / Bonferroni_N_Dataset]
final[, Significant_Bonferroni_Dataset := fifelse(Primary_Pvalue < Bonferroni_Threshold_Dataset, "YES", "NO")]
final[, FDR_Pvalue_Dataset             := p.adjust(Primary_Pvalue, method = "BH"), by = Dataset]
final[, Significant_FDR_Dataset        := fifelse(FDR_Pvalue_Dataset < 0.05, "YES", "NO")]
final[, FDR_Pvalue_Global              := p.adjust(Primary_Pvalue, method = "BH")]
final[, Significant_FDR_Global         := fifelse(FDR_Pvalue_Global < 0.05, "YES", "NO")]

fwrite(final, MASTER_OUT)
message(sprintf("Saved tissue eQTL MR summary (%d pairs) to %s", nrow(final), basename(MASTER_OUT)))
