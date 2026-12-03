# ==============================================================================
# 05_mendelian_randomization/03a_run_MR_public_GWAS.R
#
# Manuscript Section:
#   Mendelian Randomization
#
# Purpose:
#   Two-sample Mendelian Randomization evaluating causal effects of genetically
#   predicted PROLONG plasma protein abundances on public European GWAS traits:
#     - Build-specific coordinate merging (GRCh37 / GRCh38) & dynamic header mapping.
#     - On-the-fly strand complement and allele-flip harmonization finalized via
#       `TwoSampleMR::harmonise_data(..., action = 1)`.
#     - Instrument-count adaptive estimators:
#         1 SNP:   Wald ratio
#         2 SNPs:  Fixed-effects IVW + Weighted median
#         >=3 SNPs: IVW (switching from fixed-effects to multiplicative random-effects
#                  when Cochran's Q P < 0.05), MR-Egger, Weighted median, Weighted mode.
#     - Selective sensitivity suite for nominally significant pairs (primary P < 0.05):
#       MR-Egger intercept, MR-PRESSO (v1.0; 1000 permutations for >= 4 SNPs),
#       leave-one-out, and Steiger directionality test.
#     - Three-tier multiple testing control: per-trait Bonferroni, category-wide
#       Bonferroni, and category-wide Benjamini-Hochberg FDR.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(MRPRESSO)
})

setDTthreads(0)

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

METADATA_FILE <- file.path(GWAS_PUBLIC_DIR, "metadata.csv")
PRUNED_DIR    <- file.path(MR_OUT_DIR, "Pruned_Instruments")
GWAS_MR_OUT   <- file.path(MR_OUT_DIR, "GWAS_MR")
MASTER_OUT    <- file.path(GWAS_MR_OUT, "MR_Master_Summary.csv")

ensure_dir(GWAS_MR_OUT)

PVAL_THRESHOLD <- 5e-8
F_STAT_MIN     <- 10

complement <- function(alleles) chartr("ACGT", "TGCA", alleles)

standardize_outcome_columns <- function(d) {
  cols       <- names(d)
  cols_lower <- tolower(cols)

  chrom_idx <- which(cols_lower %in% c("chromosome", "#chrom", "chrom", "chr"))
  if (length(chrom_idx) == 0) chrom_idx <- which(grepl("^chr", cols_lower))
  pos_idx <- which(cols_lower %in% c("base_pair_location", "pos", "pos_b37", "bp", "position", "genpos"))
  if (length(pos_idx) == 0) pos_idx <- which(grepl("^pos", cols_lower) | grepl("^bp", cols_lower))
  alt_idx  <- which(cols_lower %in% c("effect_allele", "alt", "allele1", "ea", "a1"))
  ref_idx  <- which(cols_lower %in% c("other_allele", "ref", "allele2", "allele0", "oa", "a2", "a0"))
  beta_idx <- which(cols_lower %in% c("beta", "beta_eur", "effect_size", "effect", "b"))
  se_idx   <- which(cols_lower %in% c("standard_error", "sebeta", "se_eur", "se", "stderr"))
  p_idx    <- which(cols_lower %in% c("p_value", "pval", "pvalue", "p", "p-value", "p.value", "p_bolt_lmm", "p_value_eur"))
  if (length(p_idx) == 0) p_idx <- which(grepl("^p", cols_lower) & !grepl("pos|plat", cols_lower))
  neglog10_idx <- which(cols_lower %in% c("neglog10_pval_eur", "pvalue_neg_log10", "neglog10_p", "log10p"))
  af_idx       <- which(cols_lower %in% c("effect_allele_frequency", "af_alt", "af_eur", "af_controls_eur", "pooled_alt_af", "freq1", "eaf", "maf", "a1freq"))

  if ("markername" %in% cols_lower && length(chrom_idx) == 0 && length(pos_idx) == 0) {
    m_name <- cols[which(cols_lower == "markername")[1]]
    d[, chrom := tstrsplit(d[[m_name]], ":")[[1]]]
    d[, pos   := as.integer(tstrsplit(d[[m_name]], ":")[[2]])]
    cols       <- names(d)
    cols_lower <- tolower(cols)
    chrom_idx  <- which(cols_lower == "chrom")
    pos_idx    <- which(cols_lower == "pos")
  }

  if (length(chrom_idx) == 0 || length(pos_idx) == 0 || length(ref_idx) == 0 ||
      length(alt_idx) == 0 || length(beta_idx) == 0 || length(se_idx) == 0 ||
      (length(p_idx) == 0 && length(neglog10_idx) == 0)) {
    return(NULL)
  }

  res <- data.table(
    chrom = as.character(d[[cols[chrom_idx[1]]]]),
    pos   = as.integer(d[[cols[pos_idx[1]]]]),
    ref   = toupper(as.character(d[[cols[ref_idx[1]]]])),
    alt   = toupper(as.character(d[[cols[alt_idx[1]]]])),
    beta  = as.numeric(d[[cols[beta_idx[1]]]]),
    se    = as.numeric(d[[cols[se_idx[1]]]])
  )
  if (length(p_idx) > 0) {
    res[, pval := as.numeric(d[[cols[p_idx[1]]]])]
  } else {
    res[, pval := 10^(-as.numeric(d[[cols[neglog10_idx[1]]]]))]
  }
  res[, af := if (length(af_idx) > 0) as.numeric(d[[cols[af_idx[1]]]]) else NA_real_]
  res[, chrom := sub("^chr", "", chrom, ignore.case = TRUE)]
  res[grepl("^[0-9]+$", chrom), chrom := as.character(as.integer(chrom))]
  res
}

build_mr_input <- function(d, prot, trait, outcome_n) {
  exp_df <- data.frame(
    SNP = d$Original_GRCh37_rsid, beta.exposure = d$BETA, se.exposure = d$SE,
    effect_allele.exposure = d$A1, other_allele.exposure = d$OMITTED,
    eaf.exposure = d$MAF, pval.exposure = d$P,
    exposure = prot, id.exposure = prot, mr_keep.exposure = TRUE,
    samplesize.exposure = if ("Proteomics_N" %in% names(d)) as.numeric(d$Proteomics_N) else 160,
    stringsAsFactors = FALSE
  )
  out_df <- data.frame(
    SNP = d$Original_GRCh37_rsid, beta.outcome = d$beta_outcome, se.outcome = d$se_outcome,
    effect_allele.outcome = d$alt_aligned, other_allele.outcome = d$ref_aligned,
    eaf.outcome = d$af_outcome, pval.outcome = d$pval_outcome,
    outcome = trait, id.outcome = trait, mr_keep.outcome = TRUE,
    samplesize.outcome = as.numeric(outcome_n),
    stringsAsFactors = FALSE
  )
  dat <- tryCatch(harmonise_data(exp_df, out_df, action = 1), error = function(e) NULL)
  if (!is.null(dat)) dat <- dat[dat$mr_keep == TRUE, ]
  dat
}

run_steiger <- function(dat) {
  st <- tryCatch(directionality_test(dat), error = function(e) NULL)
  if (is.null(st) || nrow(st) == 0) {
    return(list(r2_exp = NA_real_, r2_out = NA_real_, correct_dir = NA, pval = NA_real_))
  }
  list(
    r2_exp      = st$r2_exposure[1],
    r2_out      = st$r2_outcome[1],
    correct_dir = st$correct_causal_direction[1],
    pval        = st$steiger_pval[1]
  )
}

extract_method_row <- function(mr_dt, key) {
  r <- mr_dt[grepl(key, method, ignore.case = TRUE)]
  if (nrow(r) == 0) return(list(b = NA_real_, se = NA_real_, p = NA_real_, n = NA_integer_))
  r <- r[1]
  list(b = r$b, se = r$se, p = r$pval, n = r$nsnp)
}

# ==============================================================================
# 1. CACHE CLUMPED EXPOSURE INSTRUMENTS
# ==============================================================================
if (!file.exists(METADATA_FILE)) stop("Missing GWAS metadata file: ", METADATA_FILE)
metadata <- fread(METADATA_FILE)
metadata <- metadata[!is.na(Filename) & Filename != "NA" & nzchar(Filename)]

pruned_files <- list.files(PRUNED_DIR, pattern = "_pruned\\.csv$", full.names = TRUE)
proteins     <- sub("_pruned\\.csv$", "", basename(pruned_files))

exposure_cache <- list()
for (i in seq_along(pruned_files)) {
  prot <- proteins[i]
  d    <- fread(pruned_files[i])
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
  exposure_cache[[prot]] <- d
}

# ==============================================================================
# 2. OUTER LOOP OVER PUBLIC GWAS OUTCOMES
# ==============================================================================
master <- list()

for (i in seq_len(nrow(metadata))) {
  trait_id     <- metadata$Trait_ID[i]
  trait_cat    <- metadata$Trait_Category[i]
  trait_name   <- metadata$Trait_Name[i]
  build        <- metadata$Build[i]
  filenames    <- strsplit(metadata$Filename[i], "\\s+and\\s+")[[1]]
  n_total_gwas <- metadata$N_Total[i]

  for (filename in filenames) {
    current_trait_id   <- trait_id
    current_trait_name <- trait_name
    if (length(filenames) > 1) {
      if (grepl("FEMALE", filename, ignore.case = TRUE)) {
        current_trait_id   <- paste0(trait_id, "_FEMALE")
        current_trait_name <- paste0(trait_name, " (Female)")
      } else if (grepl("MALE", filename, ignore.case = TRUE)) {
        current_trait_id   <- paste0(trait_id, "_MALE")
        current_trait_name <- paste0(trait_name, " (Male)")
      }
    }

    outcome_file <- file.path(GWAS_PUBLIC_DIR, trait_cat, filename)
    if (!file.exists(outcome_file)) next

    outcome_raw <- fread(outcome_file)
    outcome_std <- standardize_outcome_columns(outcome_raw)
    rm(outcome_raw); gc(verbose = FALSE)
    if (is.null(outcome_std)) next

    trait_sens_dir <- file.path(GWAS_MR_OUT, trait_cat, "Sensitivity")
    ensure_dir(trait_sens_dir)

    for (prot in names(exposure_cache)) {
      pruned <- exposure_cache[[prot]]
      merged <- if (build == "GRCh37") {
        merge(pruned, outcome_std, by.x = c("CHR_GRCh37", "BP_GRCh37"), by.y = c("chrom", "pos"))
      } else {
        merge(pruned, outcome_std, by.x = c("CHR_GRCh38", "BP_GRCh38"), by.y = c("chrom", "pos"))
      }
      if (nrow(merged) == 0) next

      # Pre-align outcome alleles & signs to exposure effect allele (A1) before action = 1
      idx_match      <- merged$A1 == merged$alt & merged$OMITTED == merged$ref
      idx_flip       <- merged$A1 == merged$ref & merged$OMITTED == merged$alt & !idx_match
      idx_comp_match <- merged$A1 == complement(merged$alt) & merged$OMITTED == complement(merged$ref) & !idx_match & !idx_flip
      idx_comp_flip  <- merged$A1 == complement(merged$ref) & merged$OMITTED == complement(merged$alt) & !idx_match & !idx_flip & !idx_comp_match

      merged[, `:=`(
        beta_outcome = beta,
        se_outcome   = se,
        af_outcome   = af,
        pval_outcome = pval,
        alt_aligned  = A1,
        ref_aligned  = OMITTED
      )]
      merged[idx_flip | idx_comp_flip, `:=`(
        beta_outcome = -beta_outcome,
        af_outcome   = 1 - af_outcome
      )]

      keep_mask    <- idx_match | idx_flip | idx_comp_match | idx_comp_flip
      merged_clean <- merged[keep_mask & !is.na(BETA) & !is.na(SE) & SE > 0 &
                             !is.na(beta_outcome) & !is.na(se_outcome) & se_outcome > 0 &
                             !is.na(Original_GRCh37_rsid)]
      if (nrow(merged_clean) == 0) next

      dat <- build_mr_input(merged_clean, prot, current_trait_id, n_total_gwas)
      if (is.null(dat) || nrow(dat) == 0) next
      n_kept <- nrow(dat)

      meta <- list(
        Trait_Category    = trait_cat,
        Trait_ID          = current_trait_id,
        Trait_Name        = current_trait_name,
        Filename          = filename,
        PROTEIN_ID        = prot,
        Protein_Name_Full = merged_clean$Protein_Name_Full[1],
        Gene              = merged_clean$Gene[1],
        CHR               = merged_clean$CHR_GRCh37[1],
        Lead_BP_GRCh37    = merged_clean$BP_GRCh37[which.min(merged_clean$P)],
        Lead_BP_GRCh38    = merged_clean$BP_GRCh38[which.min(merged_clean$P)],
        N_Instruments     = n_kept,
        F_Stat_Mean       = round(mean(merged_clean$F_Stat, na.rm = TRUE), 2),
        F_Stat_Min        = round(min(merged_clean$F_Stat, na.rm = TRUE), 2),
        Instrument_SNPs   = paste(merged_clean$Original_GRCh37_rsid, collapse = ";")
      )

      steiger_correct_dir <- NA
      steiger_p           <- NA_real_
      exposure_r2         <- NA_real_
      outcome_r2          <- NA_real_

      if (n_kept == 1L) {
        mr_res <- tryCatch(mr(dat, method_list = "mr_wald_ratio"), error = function(e) NULL)
        if (is.null(mr_res) || nrow(mr_res) == 0) next
        r <- as.data.table(mr_res)[1]
        if (!is.na(r$pval) && r$pval < 0.05) {
          st <- run_steiger(dat)
          steiger_correct_dir <- st$correct_dir; steiger_p <- st$pval
          exposure_r2 <- st$r2_exp; outcome_r2 <- st$r2_out
        }
        master[[length(master) + 1L]] <- data.table(
          as.data.table(meta),
          Primary_Method = "Wald Ratio", Primary_Beta = r$b, Primary_SE = r$se, Primary_Pvalue = r$pval,
          Primary_OR = exp(r$b), Primary_OR_LCI95 = exp(r$b - 1.96 * r$se), Primary_OR_UCI95 = exp(r$b + 1.96 * r$se),
          Egger_Beta = NA_real_, Egger_SE = NA_real_, Egger_Pvalue = NA_real_,
          WMedian_Beta = NA_real_, WMedian_SE = NA_real_, WMedian_Pvalue = NA_real_,
          WMode_Beta = NA_real_, WMode_SE = NA_real_, WMode_Pvalue = NA_real_,
          PRESSO_Corrected_Beta = NA_real_, PRESSO_Global_Pvalue = NA_real_,
          Egger_Intercept_Pvalue = NA_real_, CochranQ_Pvalue = NA_real_,
          Pleiotropy_Flag = "N/A: single instrument",
          Steiger_Correct_Direction = steiger_correct_dir, Steiger_Pvalue = steiger_p,
          Exposure_R2 = exposure_r2, Outcome_R2 = outcome_r2
        )
        next
      }

      if (n_kept == 2L) {
        mr_res <- tryCatch(mr(dat, method_list = c("mr_ivw_fe", "mr_weighted_median")), error = function(e) NULL)
        if (is.null(mr_res) || nrow(mr_res) == 0) next
        mr_dt <- as.data.table(mr_res)
        ivw   <- extract_method_row(mr_dt, "fixed effects")
        wm    <- extract_method_row(mr_dt, "weighted median")
        if (!is.na(ivw$p) && ivw$p < 0.05) {
          st <- run_steiger(dat)
          steiger_correct_dir <- st$correct_dir; steiger_p <- st$pval
          exposure_r2 <- st$r2_exp; outcome_r2 <- st$r2_out
        }
        master[[length(master) + 1L]] <- data.table(
          as.data.table(meta),
          Primary_Method = "IVW (fixed effects)", Primary_Beta = ivw$b, Primary_SE = ivw$se, Primary_Pvalue = ivw$p,
          Primary_OR = exp(ivw$b), Primary_OR_LCI95 = exp(ivw$b - 1.96 * ivw$se), Primary_OR_UCI95 = exp(ivw$b + 1.96 * ivw$se),
          Egger_Beta = NA_real_, Egger_SE = NA_real_, Egger_Pvalue = NA_real_,
          WMedian_Beta = wm$b, WMedian_SE = wm$se, WMedian_Pvalue = wm$p,
          WMode_Beta = NA_real_, WMode_SE = NA_real_, WMode_Pvalue = NA_real_,
          PRESSO_Corrected_Beta = NA_real_, PRESSO_Global_Pvalue = NA_real_,
          Egger_Intercept_Pvalue = NA_real_, CochranQ_Pvalue = NA_real_,
          Pleiotropy_Flag = "N/A: 2 instruments",
          Steiger_Correct_Direction = steiger_correct_dir, Steiger_Pvalue = steiger_p,
          Exposure_R2 = exposure_r2, Outcome_R2 = outcome_r2
        )
        next
      }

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
        primary_method <- "IVW (random effects)"
        primary_b <- ivw_re$b; primary_se <- ivw_re$se; primary_p <- ivw_re$p
      } else {
        primary_method <- "IVW (fixed effects)"
        primary_b <- ivw_fe$b; primary_se <- ivw_fe$se; primary_p <- ivw_fe$p
      }

      egger_int_p <- NA_real_; presso_global_p <- NA_real_; presso_corrected_b <- NA_real_
      pleio_flag  <- if (!is.na(q_p) && q_p < 0.05) "WARNING: Cochran Q p<0.05 (heterogeneity)" else "PASS"

      if (!is.na(primary_p) && primary_p < 0.05) {
        pleio_res <- tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL)
        loo_res   <- tryCatch(mr_leaveoneout(dat),     error = function(e) NULL)
        presso_res <- if (n_kept >= 4L) {
          tryCatch(
            mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                      SdOutcome = "se.outcome", SdExposure = "se.exposure",
                      OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
                      data = dat, NbDistribution = 1000, SignifThreshold = 0.05),
            error = function(e) NULL
          )
        } else NULL

        egger_int_p <- tryCatch(as.numeric(pleio_res$pval[1]), error = function(e) NA_real_)
        presso_global_p <- tryCatch(as.numeric(presso_res$`MR-PRESSO results`$`Global Test`$Pvalue), error = function(e) NA_real_)
        presso_corrected_b <- tryCatch({
          rows <- presso_res$`Main MR results`
          as.numeric(rows$`Causal Estimate`[rows$`MR Analysis` == "Outlier-corrected"])
        }, error = function(e) NA_real_)

        st <- run_steiger(dat)
        steiger_correct_dir <- st$correct_dir; steiger_p <- st$pval
        exposure_r2 <- st$r2_exp; outcome_r2 <- st$r2_out

        if (!is.na(egger_int_p) && egger_int_p < 0.05) {
          pleio_flag <- "WARNING: Egger intercept p<0.05 (directional pleiotropy)"
        } else if (!is.na(presso_global_p) && presso_global_p < 0.05) {
          pleio_flag <- "WARNING: MR-PRESSO global p<0.05 (outlier pleiotropy)"
        }

        sens_rows <- list()
        if (!is.null(het_res))   sens_rows[["het"]] <- cbind(as.data.table(het_res),   analysis = "Heterogeneity")
        if (!is.null(pleio_res)) sens_rows[["pl"]]  <- cbind(as.data.table(pleio_res), analysis = "Egger intercept")
        if (!is.null(loo_res))   sens_rows[["lo"]]  <- cbind(as.data.table(loo_res),   analysis = "Leave-one-out")
        mr_full <- copy(mr_dt); mr_full[, analysis := "MR methods"]
        sens_rows[["mr"]] <- mr_full
        fwrite(rbindlist(sens_rows, fill = TRUE),
               file.path(trait_sens_dir, paste0("Sensitivity_", prot, "_", current_trait_id, ".csv")))
      }

      master[[length(master) + 1L]] <- data.table(
        as.data.table(meta),
        Primary_Method = primary_method, Primary_Beta = primary_b, Primary_SE = primary_se, Primary_Pvalue = primary_p,
        Primary_OR = exp(primary_b), Primary_OR_LCI95 = exp(primary_b - 1.96 * primary_se), Primary_OR_UCI95 = exp(primary_b + 1.96 * primary_se),
        Egger_Beta = eg$b, Egger_SE = eg$se, Egger_Pvalue = eg$p,
        WMedian_Beta = wm$b, WMedian_SE = wm$se, WMedian_Pvalue = wm$p,
        WMode_Beta = wmo$b, WMode_SE = wmo$se, WMode_Pvalue = wmo$p,
        PRESSO_Corrected_Beta = presso_corrected_b, PRESSO_Global_Pvalue = presso_global_p,
        Egger_Intercept_Pvalue = egger_int_p, CochranQ_Pvalue = q_p,
        Pleiotropy_Flag = pleio_flag,
        Steiger_Correct_Direction = steiger_correct_dir, Steiger_Pvalue = steiger_p,
        Exposure_R2 = exposure_r2, Outcome_R2 = outcome_r2
      )
    }
    rm(outcome_std); gc(verbose = FALSE)
  }
}

# ==============================================================================
# 3. THREE-LEVEL MULTIPLE TESTING CORRECTIONS & EXPORT
# ==============================================================================
final <- rbindlist(master, fill = TRUE)
if (nrow(final) == 0) stop("No MR pairs evaluated.")
setorder(final, Trait_Category, Trait_ID, Primary_Pvalue)

final[, Bonferroni_N_Trait              := .N, by = .(Trait_ID, Filename)]
final[, Bonferroni_Threshold_Trait      := 0.05 / Bonferroni_N_Trait]
final[, Significant_Bonferroni_Trait    := fifelse(Primary_Pvalue < Bonferroni_Threshold_Trait, "YES", "NO")]

final[, Bonferroni_N_Category           := .N, by = Trait_Category]
final[, Bonferroni_Threshold_Category   := 0.05 / Bonferroni_N_Category]
final[, Significant_Bonferroni_Category := fifelse(Primary_Pvalue < Bonferroni_Threshold_Category, "YES", "NO")]

final[, FDR_Pvalue_Category             := p.adjust(Primary_Pvalue, method = "BH"), by = Trait_Category]
final[, Significant_FDR_Category        := fifelse(FDR_Pvalue_Category < 0.05, "YES", "NO")]

fwrite(final, MASTER_OUT)
message(sprintf("Saved GWAS MR summary (%d pairs; %d FDR < 0.05) to %s",
                nrow(final), sum(final$Significant_FDR_Category == "YES"), basename(MASTER_OUT)))
