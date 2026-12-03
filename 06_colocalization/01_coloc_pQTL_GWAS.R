# ==============================================================================
# 06_colocalization/01_coloc_pQTL_GWAS.R
#
# Manuscript Section:
#   Bayesian Colocalization
#
# Purpose:
#   Single-signal (`coloc.abf`, coloc v5.2.3) and multi-signal (`runsusie` +
#   `coloc.susie`, susieR v0.14.2) Bayesian colocalization between PROLONG pQTLs
#   and public GWAS outcomes:
#     - +/- 100 kb window centered on the lead instrument SNP; MHC excluded
#       (chr6: 25 - 34 Mb).
#     - Coordinate liftOver (GRCh37 -> GRCh38) via `rtracklayer` when needed.
#     - Default priors: p1 = 1e-4, p2 = 1e-4, p12 = 1e-5, with prior sensitivity
#       sweep across p12 in [1e-6, 5e-4].
#     - Exposure sdY = 1.0 (Z-score normalized pQTLs); case-control outcomes use
#       s = cases / total; quantitative outcomes use `coloc:::sdY.est` (fallback 1.0).
#     - 1000G EUR LD correlation matrix sign-aligned to effect allele orientation;
#       SuSiE executed with L = 10 causal signals and up to 50,000 iterations.
#     - Colocalization declared at PP.H4 > 0.80 under either standard or SuSiE coloc.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
  library(writexl)
  library(GenomicRanges)
  library(rtracklayer)
  library(susieR)
})

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

MR_RESULTS_FILE <- file.path(MR_OUT_DIR, "GWAS_MR", "MR_Master_Summary.csv")
METADATA_FILE   <- file.path(GWAS_PUBLIC_DIR, "metadata.csv")
PQTL_ASSOC_DIR  <- file.path(PQTL_OUT_DIR, "association")
GWAS_COLOC_OUT  <- file.path(COLOC_OUT_DIR, "pQTL_GWAS")
REPORTS_DIR     <- file.path(GWAS_COLOC_OUT, "Reports")

ensure_dir(GWAS_COLOC_OUT)
ensure_dir(REPORTS_DIR)

REGION_WINDOW_COLOC <- 100000L
P1                  <- 1e-4
P2                  <- 1e-4
P12                 <- 1e-5
SUSIE_L             <- 10L
SUSIE_MAX_ITER      <- 50000L

if (!file.exists(MR_RESULTS_FILE))    stop("Missing MR summary file: ", MR_RESULTS_FILE)
if (!file.exists(METADATA_FILE))      stop("Missing GWAS metadata file: ", METADATA_FILE)
if (!file.exists(CHAIN_HG19_TO_HG38)) stop("Missing liftover chain: ", CHAIN_HG19_TO_HG38)
if (!file.exists(paste0(REF_1000G_EUR, ".bim"))) stop("Missing 1000G EUR .bim: ", REF_1000G_EUR)

chain <- import.chain(CHAIN_HG19_TO_HG38)
bim   <- fread(paste0(REF_1000G_EUR, ".bim"), select = c(1, 2, 4, 5, 6),
               col.names = c("chr", "id", "pos", "a1_ref", "a2_ref"))

is_palindromic <- function(ea, oa) {
  paste0(toupper(ea), toupper(oa)) %in% c("AT", "TA", "CG", "GC")
}

standardize_outcome_columns <- function(d) {
  cols       <- names(d)
  cols_lower <- tolower(cols)
  chrom_idx  <- which(cols_lower %in% c("chromosome", "#chrom", "chrom", "chr"))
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
  n_idx        <- which(cols_lower %in% c("sample_size", "n_total", "n", "n_total_eur", "n_eur"))

  if ("markername" %in% cols_lower && length(chrom_idx) == 0 && length(pos_idx) == 0) {
    m_name <- cols[which(cols_lower == "markername")[1]]
    if (nrow(d) > 0) {
      d[, chrom := tstrsplit(d[[m_name]], ":")[[1]]]
      d[, pos   := as.integer(tstrsplit(d[[m_name]], ":")[[2]])]
    }
    cols <- names(d); cols_lower <- tolower(cols)
    chrom_idx <- which(cols_lower == "chrom"); pos_idx <- which(cols_lower == "pos")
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
  res[, pval := if (length(p_idx) > 0) as.numeric(d[[cols[p_idx[1]]]]) else 10^(-as.numeric(d[[cols[neglog10_idx[1]]]]))]
  res[, af   := if (length(af_idx) > 0) as.numeric(d[[cols[af_idx[1]]]]) else NA_real_]
  res[, N    := if (length(n_idx) > 0) as.integer(d[[cols[n_idx[1]]]]) else NA_integer_]
  res[, chrom := sub("^chr", "", chrom, ignore.case = TRUE)]
  res[grepl("^[0-9]+$", chrom), chrom := as.character(as.integer(chrom))]
  res
}

# Load FDR-significant MR hits and exclude MHC locus (chr6: 25 - 34 Mb)
mr_hits <- fread(MR_RESULTS_FILE)[Significant_FDR_Category == "YES"]
mr_hits[, CHR_clean := sub("^chr", "", as.character(CHR), ignore.case = TRUE)]
mr_hits <- mr_hits[!(CHR_clean == "6" &
                     ((Lead_BP_GRCh37 >= 25000000L & Lead_BP_GRCh37 <= 34000000L) |
                      (Lead_BP_GRCh38 >= 25000000L & Lead_BP_GRCh38 <= 34000000L)))]
mr_hits <- mr_hits[!grepl("^HLA", Gene, ignore.case = TRUE)]

metadata  <- fread(METADATA_FILE)
meta_cols <- unique(metadata[, .(Trait_ID, Build, Trait_Type, N_Total, N_Cases, N_Controls)], by = "Trait_ID")
mr_hits   <- merge(mr_hits, meta_cols, by = "Trait_ID", all.x = TRUE)

coloc_summary_list    <- list()
pairwise_signals_list <- list()

for (i in seq_len(nrow(mr_hits))) {
  gene_name     <- mr_hits$Gene[i]
  prot_id       <- mr_hits$PROTEIN_ID[i]
  trait_id      <- mr_hits$Trait_ID[i]
  chr_name      <- mr_hits$CHR_clean[i]
  lead_pos_37   <- as.integer(mr_hits$Lead_BP_GRCh37[i])
  lead_pos_38   <- as.integer(mr_hits$Lead_BP_GRCh38[i])
  gwas_build    <- mr_hits$Build[i]
  gwas_filename <- mr_hits$Filename[i]
  gwas_category <- mr_hits$Trait_Category[i]
  gwas_n_total  <- as.numeric(mr_hits$N_Total[i])
  gwas_n_cases  <- as.numeric(mr_hits$N_Cases[i])

  prolong_file <- file.path(PQTL_ASSOC_DIR, paste0("PROLONG_Abundance_chr", chr_name, ".", prot_id, ".glm.linear"))
  gwas_file    <- file.path(GWAS_PUBLIC_DIR, gwas_category, gwas_filename)
  if (!file.exists(prolong_file) || !file.exists(gwas_file)) next

  coloc_start_37 <- lead_pos_37 - REGION_WINDOW_COLOC
  coloc_end_37   <- lead_pos_37 + REGION_WINDOW_COLOC
  coloc_start_38 <- lead_pos_38 - REGION_WINDOW_COLOC
  coloc_end_38   <- lead_pos_38 + REGION_WINDOW_COLOC

  pqtl_raw <- fread(prolong_file)
  pqtl     <- pqtl_raw[TEST == "ADD" & !is.na(BETA) & !is.na(SE) & POS >= coloc_start_37 & POS <= coloc_end_37]
  if (nrow(pqtl) < 5) next

  gwas_std <- standardize_outcome_columns(fread(gwas_file))
  if (is.null(gwas_std)) next

  fg <- if (gwas_build == "GRCh37") {
    gwas_std[chrom == chr_name & pos >= coloc_start_37 & pos <= coloc_end_37]
  } else {
    gwas_std[chrom == chr_name & pos >= coloc_start_38 & pos <= coloc_end_38]
  }
  if (nrow(fg) < 5) next

  bim_sub <- bim[chr == as.integer(chr_name) & pos >= coloc_start_37 & pos <= coloc_end_37]

  if (gwas_build == "GRCh38") {
    pqtl[, UCSC_CHR := paste0("chr", `#CHROM`)]
    gr_37 <- GRanges(seqnames = pqtl$UCSC_CHR, ranges = IRanges(start = pqtl$POS, end = pqtl$POS), index = seq_len(nrow(pqtl)))
    gr_38_df <- as.data.table(as.data.frame(unlist(liftOver(gr_37, chain))))
    if (nrow(gr_38_df) == 0) next
    gr_38_df <- gr_38_df[!duplicated(index)]
    pqtl_aligned <- pqtl[gr_38_df$index]
    pqtl_aligned[, BP_GRCh38 := gr_38_df$start]
    merged_pos <- merge(
      pqtl_aligned[, .(POS, BP_GRCh38, EA.x = A1, OA.x = OMITTED, BETA_pqtl = BETA, SE_pqtl = SE, P_pqtl = P, EAF_pqtl = A1_FREQ)],
      fg[, .(pos, EA.y = alt, OA.y = ref, BETA_fg = beta, SE_fg = se, P_fg = pval, EAF_fg = af, N_gwas = N)],
      by.x = "BP_GRCh38", by.y = "pos"
    )
  } else {
    merged_pos <- merge(
      pqtl[, .(POS, EA.x = A1, OA.x = OMITTED, BETA_pqtl = BETA, SE_pqtl = SE, P_pqtl = P, EAF_pqtl = A1_FREQ)],
      fg[, .(pos, EA.y = alt, OA.y = ref, BETA_fg = beta, SE_fg = se, P_fg = pval, EAF_fg = af, N_gwas = N)],
      by.x = "POS", by.y = "pos"
    )
  }

  merged <- merge(merged_pos, bim_sub[, .(pos, SNP = id, a1_ref, a2_ref)], by.x = "POS", by.y = "pos")
  if (nrow(merged) < 5) next

  merged[, `:=`(BETA_fg_aligned = NA_real_, EAF_fg_aligned = NA_real_, allele_match = FALSE, palindromic = FALSE)]
  for (j in seq_len(nrow(merged))) {
    ea_x <- toupper(merged$EA.x[j]); oa_x <- toupper(merged$OA.x[j])
    ea_y <- toupper(merged$EA.y[j]); oa_y <- toupper(merged$OA.y[j])
    comp_ea_y <- chartr("ATCG", "TAGC", ea_y); comp_oa_y <- chartr("ATCG", "TAGC", oa_y)
    is_pal <- is_palindromic(ea_x, oa_x)
    merged$palindromic[j] <- is_pal
    if (!is_pal) {
      if ((ea_y == ea_x && oa_y == oa_x) || (comp_ea_y == ea_x && comp_oa_y == oa_x)) {
        merged$allele_match[j]    <- TRUE
        merged$BETA_fg_aligned[j] <- merged$BETA_fg[j]
        merged$EAF_fg_aligned[j]  <- merged$EAF_fg[j]
      } else if ((ea_y == oa_x && oa_y == ea_x) || (comp_ea_y == oa_x && comp_oa_y == ea_x)) {
        merged$allele_match[j]    <- TRUE
        merged$BETA_fg_aligned[j] <- -merged$BETA_fg[j]
        merged$EAF_fg_aligned[j]  <- 1 - merged$EAF_fg[j]
      }
    }
  }

  merged[, `:=`(
    MAF_pqtl       = pmin(EAF_pqtl, 1 - EAF_pqtl),
    MAF_fg_aligned = pmin(EAF_fg_aligned, 1 - EAF_fg_aligned),
    maf_flag       = !is.na(EAF_fg_aligned) & abs(EAF_pqtl - EAF_fg_aligned) > 0.2
  )]

  clean <- merged[
    allele_match & !palindromic & !maf_flag &
    !is.na(BETA_pqtl) & !is.na(BETA_fg_aligned) & !is.na(SE_pqtl) & !is.na(SE_fg) &
    MAF_pqtl > 0.01 & MAF_pqtl < 0.5 & MAF_fg_aligned > 0.01 & MAF_fg_aligned < 0.5
  ]
  if (nrow(clean) < 5) next

  s_param      <- if (!is.na(gwas_n_cases) && !is.na(gwas_n_total) && gwas_n_total > 0) gwas_n_cases / gwas_n_total else NA_real_
  locus_gwas_n <- if ("N_gwas" %in% names(clean) && any(!is.na(clean$N_gwas))) as.numeric(median(clean$N_gwas, na.rm = TRUE)) else gwas_n_total

  dataset1 <- list(
    beta = clean$BETA_pqtl, varbeta = clean$SE_pqtl^2, snp = clean$SNP,
    position = clean$POS, type = "quant", sdY = 1.0, N = pqtl$OBS_CT[1], MAF = clean$MAF_pqtl
  )
  dataset2 <- if (!is.na(s_param)) {
    list(
      beta = clean$BETA_fg_aligned, varbeta = clean$SE_fg^2, snp = clean$SNP,
      position = clean$POS, type = "cc", s = s_param, N = locus_gwas_n, MAF = clean$MAF_fg_aligned
    )
  } else {
    est_sdY <- coloc:::sdY.est(vbeta = clean$SE_fg^2, maf = clean$MAF_fg_aligned, n = locus_gwas_n)
    if (is.na(est_sdY) || est_sdY <= 0) est_sdY <- 1.0
    list(
      beta = clean$BETA_fg_aligned, varbeta = clean$SE_fg^2, snp = clean$SNP,
      position = clean$POS, type = "quant", sdY = est_sdY, N = locus_gwas_n, MAF = clean$MAF_fg_aligned
    )
  }

  coloc_res <- suppressMessages(coloc.abf(dataset1 = dataset1, dataset2 = dataset2, p1 = P1, p2 = P2, p12 = P12))
  pp_abf    <- coloc_res$summary

  # Prior sensitivity sweep across p12 in [1e-6, 5e-4]
  p12_vals <- c(1e-6, 5e-6, 1e-5, 5e-5, 1e-4, 5e-4)
  sens_dt  <- rbindlist(lapply(p12_vals, function(p12_t) {
    res <- suppressMessages(coloc.abf(dataset1 = dataset1, dataset2 = dataset2, p1 = P1, p2 = P2, p12 = p12_t))
    data.table(p12 = p12_t, PP.H3 = res$summary["PP.H3.abf"], PP.H4 = res$summary["PP.H4.abf"])
  }))

  # Multi-signal SuSiE colocalization using sign-aligned 1000G EUR LD matrix
  susie_coloc_res <- NULL
  n_cs_pQTL       <- NA_integer_
  n_cs_GWAS       <- NA_integer_

  if (nzchar(PLINK19_BIN)) {
    temp_snps <- tempfile(fileext = ".txt")
    temp_out  <- tempfile()
    writeLines(clean$SNP, temp_snps)

    system2(PLINK19_BIN, c("--bfile", shQuote(REF_1000G_EUR), "--chr", chr_name,
                           "--extract", shQuote(temp_snps), "--write-snplist",
                           "--out", shQuote(temp_out), "--keep-allele-order", "--silent"),
            stdout = FALSE, stderr = FALSE)
    snps_ordered <- if (file.exists(paste0(temp_out, ".snplist"))) readLines(paste0(temp_out, ".snplist")) else character(0)

    ld_mat <- NULL
    if (length(snps_ordered) >= 5L) {
      system2(PLINK19_BIN, c("--bfile", shQuote(REF_1000G_EUR), "--chr", chr_name,
                             "--extract", shQuote(temp_snps), "--r", "square",
                             "--out", shQuote(temp_out), "--keep-allele-order", "--silent"),
              stdout = FALSE, stderr = FALSE)
      if (file.exists(paste0(temp_out, ".ld"))) {
        ld_mat <- as.matrix(fread(paste0(temp_out, ".ld"), header = FALSE))
        rownames(ld_mat) <- colnames(ld_mat) <- snps_ordered
      }
    }
    unlink(c(temp_snps, list.files(dirname(temp_out), pattern = paste0("^", basename(temp_out)), full.names = TRUE)))

    if (!is.null(ld_mat)) {
      snps_coloc <- intersect(snps_ordered, clean$SNP)
      if (length(snps_coloc) >= 5L) {
        setkey(clean, SNP)
        clean_aligned  <- clean[snps_coloc][!is.na(POS)]
        final_snps     <- clean_aligned$SNP
        ld_mat_aligned <- ld_mat[final_snps, final_snps, drop = FALSE]

        s_vec <- ifelse(clean_aligned$EA.x == clean_aligned$a1_ref, 1, -1)
        s_vec[is.na(s_vec)] <- 1
        ld_mat_aligned <- diag(s_vec) %*% ld_mat_aligned %*% diag(s_vec)
        diag(ld_mat_aligned) <- 1.0
        rownames(ld_mat_aligned) <- colnames(ld_mat_aligned) <- final_snps

        d1_susie <- modifyList(dataset1, list(
          LD = ld_mat_aligned, beta = clean_aligned$BETA_pqtl, varbeta = clean_aligned$SE_pqtl^2,
          snp = final_snps, position = clean_aligned$POS, MAF = clean_aligned$MAF_pqtl
        ))
        d2_susie <- modifyList(dataset2, list(
          LD = ld_mat_aligned, beta = clean_aligned$BETA_fg_aligned, varbeta = clean_aligned$SE_fg^2,
          snp = final_snps, position = clean_aligned$POS, MAF = clean_aligned$MAF_fg_aligned
        ))

        res_pQTL <- tryCatch(runsusie(d1_susie, L = SUSIE_L, max_iter = SUSIE_MAX_ITER, check_types = TRUE), error = function(e) NULL)
        res_GWAS <- tryCatch(runsusie(d2_susie, L = SUSIE_L, max_iter = SUSIE_MAX_ITER, check_types = TRUE), error = function(e) NULL)

        if (!is.null(res_pQTL) && isTRUE(res_pQTL$converged) &&
            !is.null(res_GWAS) && isTRUE(res_GWAS$converged)) {
          n_cs_pQTL       <- length(res_pQTL$sets$cs)
          n_cs_GWAS       <- length(res_GWAS$sets$cs)
          susie_coloc_res <- tryCatch(coloc.susie(res_pQTL, res_GWAS), error = function(e) NULL)
        }
      }
    }
  }

  best_pp4 <- if (!is.null(susie_coloc_res) && !is.null(susie_coloc_res$summary) && nrow(susie_coloc_res$summary) > 0) {
    max(susie_coloc_res$summary$PP.H4.abf, na.rm = TRUE)
  } else NA_real_

  coloc_status <- if (pp_abf["PP.H4.abf"] > 0.80) {
    "YES (via coloc.abf)"
  } else if (!is.na(best_pp4) && best_pp4 > 0.80) {
    "YES (resolved via coloc.susie)"
  } else {
    "NO"
  }

  coloc_summary_list[[length(coloc_summary_list) + 1L]] <- data.table(
    PROTEIN_ID               = prot_id,
    Gene                     = gene_name,
    Trait_ID                 = trait_id,
    Trait_Category           = gwas_category,
    COLOCALIZED              = coloc_status,
    Primary_PP_H0_abf        = pp_abf["PP.H0.abf"],
    Primary_PP_H1_abf        = pp_abf["PP.H1.abf"],
    Primary_PP_H2_abf        = pp_abf["PP.H2.abf"],
    Primary_PP_H3_abf        = pp_abf["PP.H3.abf"],
    Primary_PP_H4_abf        = pp_abf["PP.H4.abf"],
    p12_Min_PP_H4            = min(sens_dt$PP.H4, na.rm = TRUE),
    p12_Max_PP_H4            = max(sens_dt$PP.H4, na.rm = TRUE),
    pQTL_Credible_Sets_Count = ifelse(is.na(n_cs_pQTL), 0L, n_cs_pQTL),
    GWAS_Credible_Sets_Count = ifelse(is.na(n_cs_GWAS), 0L, n_cs_GWAS),
    SuSiE_Best_PP_H4         = best_pp4,
    N_Shared_SNPs            = nrow(clean)
  )

  if (!is.null(susie_coloc_res) && !is.null(susie_coloc_res$summary) && nrow(susie_coloc_res$summary) > 0) {
    ps <- as.data.table(susie_coloc_res$summary)
    ps[, `:=`(PROTEIN_ID = prot_id, Gene = gene_name, Trait_ID = trait_id)]
    pairwise_signals_list[[length(pairwise_signals_list) + 1L]] <- ps
  }
}

xlsx_out <- file.path(GWAS_COLOC_OUT, "Colocalization_pQTL_GWAS.xlsx")
writexl::write_xlsx(
  list(
    SuSiE_Coloc_Summary  = rbindlist(coloc_summary_list, fill = TRUE),
    All_Pairwise_Signals = rbindlist(pairwise_signals_list, fill = TRUE)
  ),
  path = xlsx_out
)
message("Saved pQTL-GWAS colocalization summary to: ", basename(xlsx_out))
