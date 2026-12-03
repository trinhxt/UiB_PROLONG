# ==============================================================================
# 06_colocalization/02_coloc_pQTL_eQTL.R
#
# Manuscript Section:
#   Bayesian Colocalization
#
# Purpose:
#   Single- and multi-signal Bayesian colocalization (`coloc.abf` + `runsusie` /
#   `coloc.susie`, L = 10, up to 50,000 iterations) between PROLONG cis-pQTLs
#   and tissue eQTL datasets (GTEx v8, Brotman 2025 Adipose, Broadaway 2024 Liver,
#   and Susztak / Liu 2025 Kidney Glomeruli & Tubule) within +/- 100 kb of the
#   lead instrument SNP, imputing missing eQTL allele frequencies from the
#   1000 Genomes European (EUR) reference panel.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
  library(writexl)
  library(GenomicRanges)
  library(rtracklayer)
  library(susieR)
  library(Rsamtools)
})

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

MR_RESULTS_FILE <- file.path(MR_OUT_DIR, "GWAS_MR", "MR_Master_Summary.csv")
PRUNED_DIR      <- file.path(MR_OUT_DIR, "Pruned_Instruments")
PQTL_ASSOC_DIR  <- file.path(PQTL_OUT_DIR, "association")
EQTL_COLOC_OUT  <- file.path(COLOC_OUT_DIR, "pQTL_eQTL")

ensure_dir(EQTL_COLOC_OUT)

REGION_WINDOW_COLOC <- 100000L
P1                  <- 1e-4
P2                  <- 1e-4
P12                 <- 1e-5
SUSIE_L             <- 10L
SUSIE_MAX_ITER      <- 50000L

if (!file.exists(MR_RESULTS_FILE))               stop("Missing MR summary file: ", MR_RESULTS_FILE)
if (!file.exists(CHAIN_HG19_TO_HG38))            stop("Missing liftover chain: ", CHAIN_HG19_TO_HG38)
if (!file.exists(paste0(REF_1000G_EUR, ".bim"))) stop("Missing 1000G EUR .bim: ", REF_1000G_EUR)

chain <- import.chain(CHAIN_HG19_TO_HG38)
bim   <- fread(paste0(REF_1000G_EUR, ".bim"), select = c(1, 2, 4, 5, 6),
               col.names = c("chr", "id", "pos", "a1_ref", "a2_ref"))

is_palindromic <- function(ea, oa) paste0(toupper(ea), toupper(oa)) %in% c("AT", "TA", "CG", "GC")
complement     <- function(alleles) chartr("ACGT", "TGCA", alleles)

run_coloc_locus <- function(merged_pos, pqtl_n, ds_name, ds_type, prot_id, gene_symbol_target, chr_name, lead_pos_37) {
  coloc_start_37 <- lead_pos_37 - REGION_WINDOW_COLOC
  coloc_end_37   <- lead_pos_37 + REGION_WINDOW_COLOC
  bim_sub <- bim[chr == as.integer(chr_name) & pos >= coloc_start_37 & pos <= coloc_end_37]

  merged <- merge(merged_pos, bim_sub[, .(pos, SNP = id, a1_ref, a2_ref)], by.x = "POS", by.y = "pos")
  if (nrow(merged) < 5) return(NULL)

  # Impute missing outcome eQTL EAFs using 1000G EUR reference allele frequencies
  merged[, EAF_fg_imputed := EAF_fg]
  if (any(is.na(merged$EAF_fg_imputed)) && nzchar(PLINK19_BIN)) {
    temp_snps <- tempfile(fileext = ".txt")
    temp_out  <- tempfile()
    writeLines(merged$SNP, temp_snps)
    system2(PLINK19_BIN, c("--bfile", shQuote(REF_1000G_EUR), "--chr", chr_name,
                           "--extract", shQuote(temp_snps), "--freq",
                           "--out", shQuote(temp_out), "--keep-allele-order", "--silent"),
            stdout = FALSE, stderr = FALSE)
    frq_file <- paste0(temp_out, ".frq")
    if (file.exists(frq_file)) {
      ref_frq <- fread(frq_file)
      merged  <- merge(merged, ref_frq[, .(SNP, ref_A1 = A1, ref_A2 = A2, ref_MAF = MAF)], by = "SNP", all.x = TRUE)
      for (k in which(is.na(merged$EAF_fg_imputed))) {
        ea_y <- toupper(merged$EA.y[k])
        ra1  <- toupper(merged$ref_A1[k]); ra2 <- toupper(merged$ref_A2[k])
        if (!is.na(ra1) && !is.na(merged$ref_MAF[k])) {
          if (ea_y == ra1 || complement(ea_y) == ra1) {
            merged$EAF_fg_imputed[k] <- merged$ref_MAF[k]
          } else if (!is.na(ra2) && (ea_y == ra2 || complement(ea_y) == ra2)) {
            merged$EAF_fg_imputed[k] <- 1 - merged$ref_MAF[k]
          }
        }
      }
    }
    unlink(c(temp_snps, list.files(dirname(temp_out), pattern = paste0("^", basename(temp_out)), full.names = TRUE)))
  }

  merged[, `:=`(BETA_fg_aligned = NA_real_, EAF_fg_aligned = NA_real_, allele_match = FALSE, palindromic = FALSE)]
  for (j in seq_len(nrow(merged))) {
    ea_x <- toupper(merged$EA.x[j]); oa_x <- toupper(merged$OA.x[j])
    ea_y <- toupper(merged$EA.y[j]); oa_y <- toupper(merged$OA.y[j])
    is_pal <- is_palindromic(ea_x, oa_x)
    merged$palindromic[j] <- is_pal
    if (!is_pal) {
      if ((ea_y == ea_x && oa_y == oa_x) || (complement(ea_y) == ea_x && complement(oa_y) == oa_x)) {
        merged$allele_match[j]    <- TRUE
        merged$BETA_fg_aligned[j] <- merged$BETA_fg[j]
        merged$EAF_fg_aligned[j]  <- merged$EAF_fg_imputed[j]
      } else if ((ea_y == oa_x && oa_y == ea_x) || (complement(ea_y) == oa_x && complement(oa_y) == ea_x)) {
        merged$allele_match[j]    <- TRUE
        merged$BETA_fg_aligned[j] <- -merged$BETA_fg[j]
        merged$EAF_fg_aligned[j]  <- 1 - merged$EAF_fg_imputed[j]
      }
    }
  }

  merged[, `:=`(
    MAF_pqtl       = pmin(EAF_pqtl, 1 - EAF_pqtl),
    MAF_fg_aligned = fifelse(is.na(EAF_fg_aligned), pmin(EAF_pqtl, 1 - EAF_pqtl), pmin(EAF_fg_aligned, 1 - EAF_fg_aligned)),
    maf_flag       = !is.na(EAF_fg_aligned) & abs(EAF_pqtl - EAF_fg_aligned) > 0.2
  )]

  clean <- merged[
    allele_match & !palindromic & !maf_flag &
    !is.na(BETA_pqtl) & !is.na(BETA_fg_aligned) & !is.na(SE_pqtl) & !is.na(SE_fg) &
    MAF_pqtl > 0.01 & MAF_pqtl < 0.5 & MAF_fg_aligned > 0.01 & MAF_fg_aligned < 0.5
  ]
  if (nrow(clean) < 5) return(NULL)

  locus_n <- if ("N_gwas" %in% names(clean) && any(!is.na(clean$N_gwas))) {
    as.numeric(median(clean$N_gwas, na.rm = TRUE))
  } else if (ds_type == "Brotman") 2344 else if (ds_type == "Broadaway") 1183 else 500

  est_sdY <- coloc:::sdY.est(vbeta = clean$SE_fg^2, maf = clean$MAF_fg_aligned, n = locus_n)
  if (is.na(est_sdY) || est_sdY <= 0) est_sdY <- 1.0

  dataset1 <- list(
    beta = clean$BETA_pqtl, varbeta = clean$SE_pqtl^2, snp = clean$SNP,
    position = clean$POS, type = "quant", sdY = 1.0, N = pqtl_n, MAF = clean$MAF_pqtl
  )
  dataset2 <- list(
    beta = clean$BETA_fg_aligned, varbeta = clean$SE_fg^2, snp = clean$SNP,
    position = clean$POS, type = "quant", sdY = est_sdY, N = locus_n, MAF = clean$MAF_fg_aligned
  )

  pp_abf <- suppressMessages(coloc.abf(dataset1 = dataset1, dataset2 = dataset2, p1 = P1, p2 = P2, p12 = P12))$summary

  susie_coloc_res <- NULL
  n_cs_pQTL       <- NA_integer_
  n_cs_eQTL       <- NA_integer_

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

        d1_s <- modifyList(dataset1, list(
          LD = ld_mat_aligned, beta = clean_aligned$BETA_pqtl, varbeta = clean_aligned$SE_pqtl^2,
          snp = final_snps, position = clean_aligned$POS, MAF = clean_aligned$MAF_pqtl
        ))
        d2_s <- modifyList(dataset2, list(
          LD = ld_mat_aligned, beta = clean_aligned$BETA_fg_aligned, varbeta = clean_aligned$SE_fg^2,
          snp = final_snps, position = clean_aligned$POS, MAF = clean_aligned$MAF_fg_aligned
        ))

        res_p <- tryCatch(runsusie(d1_s, L = SUSIE_L, max_iter = SUSIE_MAX_ITER, check_types = TRUE), error = function(e) NULL)
        res_e <- tryCatch(runsusie(d2_s, L = SUSIE_L, max_iter = SUSIE_MAX_ITER, check_types = TRUE), error = function(e) NULL)
        if (!is.null(res_p) && isTRUE(res_p$converged) && !is.null(res_e) && isTRUE(res_e$converged)) {
          n_cs_pQTL       <- length(res_p$sets$cs)
          n_cs_eQTL       <- length(res_e$sets$cs)
          susie_coloc_res <- tryCatch(coloc.susie(res_p, res_e), error = function(e) NULL)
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

  data.table(
    PROTEIN_ID               = prot_id,
    Outcome_Gene_Symbol      = gene_symbol_target,
    Dataset                  = ds_name,
    Dataset_Type             = ds_type,
    COLOCALIZED              = coloc_status,
    Primary_PP_H3_abf        = pp_abf["PP.H3.abf"],
    Primary_PP_H4_abf        = pp_abf["PP.H4.abf"],
    pQTL_Credible_Sets_Count = ifelse(is.na(n_cs_pQTL), 0L, n_cs_pQTL),
    eQTL_Credible_Sets_Count = ifelse(is.na(n_cs_eQTL), 0L, n_cs_eQTL),
    SuSiE_Best_PP_H4         = best_pp4,
    N_Shared_SNPs            = nrow(clean)
  )
}

# Identify FDR-significant non-HLA MR exposure proteins
mr_results <- fread(MR_RESULTS_FILE)[Significant_FDR_Category == "YES"]
mr_results[, CHR_clean := sub("^chr", "", as.character(CHR), ignore.case = TRUE)]
mr_results <- mr_results[!(CHR_clean == "6" &
                           ((Lead_BP_GRCh37 >= 25000000L & Lead_BP_GRCh37 <= 34000000L) |
                            (Lead_BP_GRCh38 >= 25000000L & Lead_BP_GRCh38 <= 34000000L)))]
mr_results <- mr_results[!grepl("^HLA", Gene, ignore.case = TRUE)]
sig_proteins <- unique(mr_results[, .(PROTEIN_ID, Gene)])

egenes_files <- list.files(file.path(EQTL_PUBLIC_DIR, "GTEx"), pattern = "\\.v8\\.egenes\\.txt\\.gz$", full.names = TRUE)
gene_map <- unique(rbindlist(lapply(egenes_files, function(ef) {
  em <- fread(ef, select = c("gene_id", "gene_name"))
  em[, gene_id := sub("\\..*$", "", gene_id)]
  em
})), by = "gene_name")

sig_proteins <- merge(sig_proteins, gene_map, by.x = "Gene", by.y = "gene_name", all.x = TRUE)
sig_proteins <- sig_proteins[!is.na(gene_id)]

gtex_tissues <- c("Adipose_Subcutaneous", "Adrenal_Gland", "Artery_Aorta", "Artery_Coronary",
                  "Artery_Tibial", "Brain_Hypothalamus", "Breast_Mammary_Tissue", "Kidney_Cortex",
                  "Liver", "Muscle_Skeletal", "Nerve_Tibial", "Pancreas", "Whole_Blood")

datasets_dt <- rbindlist(list(
  data.table(Dataset = paste0("GTEx_", gtex_tissues), Dataset_Type = "GTEx"),
  data.table(Dataset = "Adipose_Brotman2025",         Dataset_Type = "Brotman"),
  data.table(Dataset = "Liver_Broadaway2024",         Dataset_Type = "Broadaway"),
  data.table(Dataset = "Kidney_Glomeruli_Susztak",    Dataset_Type = "Susztak"),
  data.table(Dataset = "Kidney_Tubule_Susztak",       Dataset_Type = "Susztak")
))

summary_rows <- list()

for (d_idx in seq_len(nrow(datasets_dt))) {
  ds_name <- datasets_dt$Dataset[d_idx]
  ds_type <- datasets_dt$Dataset_Type[d_idx]

  for (p_idx in seq_len(nrow(sig_proteins))) {
    prot_id     <- sig_proteins$PROTEIN_ID[p_idx]
    gene_sym    <- sig_proteins$Gene[p_idx]
    gene_id_tgt <- sig_proteins$gene_id[p_idx]

    pruned_file <- file.path(PRUNED_DIR, paste0(prot_id, "_pruned.csv"))
    if (!file.exists(pruned_file)) next
    pruned_dt <- fread(pruned_file)
    if (nrow(pruned_dt) == 0) next
    lead_row    <- pruned_dt[which.min(P)]
    chr_name    <- sub("^chr", "", as.character(lead_row$CHR_GRCh37[1]), ignore.case = TRUE)
    lead_pos_37 <- as.integer(lead_row$BP_GRCh37[1])
    lead_pos_38 <- as.integer(lead_row$BP_GRCh38[1])

    prolong_file <- file.path(PQTL_ASSOC_DIR, paste0("PROLONG_Abundance_chr", chr_name, ".", prot_id, ".glm.linear"))
    if (!file.exists(prolong_file)) next
    pqtl_raw <- fread(prolong_file)
    pqtl     <- pqtl_raw[TEST == "ADD" & !is.na(BETA) & !is.na(SE) &
                         POS >= (lead_pos_37 - REGION_WINDOW_COLOC) &
                         POS <= (lead_pos_37 + REGION_WINDOW_COLOC)]
    if (nrow(pqtl) < 5) next

    merged_pos <- NULL
    if (ds_type == "GTEx") {
      tissue_name <- sub("^GTEx_", "", ds_name)
      f_gtex <- file.path(EQTL_PUBLIC_DIR, "GTEx", paste0(tissue_name, ".tsv.gz"))
      if (!file.exists(f_gtex)) next
      hdr <- names(fread(f_gtex, nrows = 0))
      gr  <- GRanges(seqnames = chr_name,
                     ranges = IRanges(start = lead_pos_38 - REGION_WINDOW_COLOC,
                                      end   = lead_pos_38 + REGION_WINDOW_COLOC))
      lines <- unlist(tryCatch(scanTabix(TabixFile(f_gtex), param = gr), error = function(e) NULL), use.names = FALSE)
      if (length(lines) == 0) next
      fg <- fread(text = paste(lines, collapse = "\n"), header = FALSE)
      setnames(fg, hdr)
      fg <- fg[sub("\\..*$", "", gene_id) == gene_id_tgt]
      if (nrow(fg) < 5) next

      pqtl[, UCSC_CHR := paste0("chr", `#CHROM`)]
      gr_37    <- GRanges(seqnames = pqtl$UCSC_CHR, ranges = IRanges(start = pqtl$POS, end = pqtl$POS), index = seq_len(nrow(pqtl)))
      gr_38_df <- as.data.table(as.data.frame(unlist(liftOver(gr_37, chain))))
      if (nrow(gr_38_df) == 0) next
      gr_38_df <- gr_38_df[!duplicated(index)]
      pqtl_al  <- pqtl[gr_38_df$index][, BP_GRCh38 := gr_38_df$start]

      merged_pos <- merge(
        pqtl_al[, .(POS, BP_GRCh38, EA.x = A1, OA.x = OMITTED, BETA_pqtl = BETA, SE_pqtl = SE, P_pqtl = P, EAF_pqtl = A1_FREQ)],
        fg[, .(pos = as.integer(position), EA.y = toupper(alt), OA.y = toupper(ref),
               BETA_fg = as.numeric(beta), SE_fg = as.numeric(se), P_fg = as.numeric(pvalue),
               EAF_fg = as.numeric(maf), N_gwas = as.integer(an / 2))],
        by.x = "BP_GRCh38", by.y = "pos"
      )
    } else if (ds_type == "Brotman") {
      f_chr <- file.path(EQTL_PUBLIC_DIR, "Brotman2025", "Adipose_tissue_marginal_byChr_AllAncestry",
                         paste0("AllAncestry_marginal_local_eQTL_meta_chr", chr_name, ".txt"))
      if (!file.exists(f_chr)) next
      fg <- fread(f_chr)[sub("\\..*$", "", ENSG) == gene_id_tgt &
                         pos >= (lead_pos_37 - REGION_WINDOW_COLOC) &
                         pos <= (lead_pos_37 + REGION_WINDOW_COLOC)]
      if (nrow(fg) < 5) next
      merged_pos <- merge(
        pqtl[, .(POS, EA.x = A1, OA.x = OMITTED, BETA_pqtl = BETA, SE_pqtl = SE, P_pqtl = P, EAF_pqtl = A1_FREQ)],
        fg[, .(pos = as.integer(pos), EA.y = toupper(alt), OA.y = toupper(ref),
               BETA_fg = as.numeric(beta), SE_fg = as.numeric(se), P_fg = as.numeric(pval),
               EAF_fg = NA_real_, N_gwas = N)],
        by.x = "POS", by.y = "pos"
      )
    } else if (ds_type == "Broadaway") {
      f_chr <- file.path(EQTL_PUBLIC_DIR, "Broadaway2024", "Liver_eQTL",
                         paste0("chr", chr_name, "_marginal_summary_results.tsv"))
      if (!file.exists(f_chr)) next
      fg <- fread(f_chr)[sub("\\..*$", "", ENSG) == gene_id_tgt &
                         POS >= (lead_pos_37 - REGION_WINDOW_COLOC) &
                         POS <= (lead_pos_37 + REGION_WINDOW_COLOC)]
      if (nrow(fg) < 5) next
      merged_pos <- merge(
        pqtl[, .(POS, EA.x = A1, OA.x = OMITTED, BETA_pqtl = BETA, SE_pqtl = SE, P_pqtl = P, EAF_pqtl = A1_FREQ)],
        fg[, .(pos = as.integer(POS), EA.y = toupper(EA), OA.y = toupper(NEA),
               BETA_fg = as.numeric(Beta), SE_fg = as.numeric(SE), P_fg = as.numeric(PVAL),
               EAF_fg = as.numeric(EAF), N_gwas = N)],
        by.x = "POS", by.y = "pos"
      )
    } else if (ds_type == "Susztak") {
      fname <- ifelse(grepl("Glomeruli", ds_name),
                      "Kidney_ASE_RASQUAL_522_Glomeruli_Significant_Associations.txt.gz",
                      "Kidney_ASE_RASQUAL_613_Tubule_Significant_Associations.txt.gz")
      f_susz <- file.path(EQTL_PUBLIC_DIR, "Susztak", fname)
      if (!file.exists(f_susz)) next
      fg <- fread(f_susz)[Chromosome == as.integer(chr_name) &
                          sub("\\..*$", "", GeneID) == gene_id_tgt &
                          POS >= (lead_pos_37 - REGION_WINDOW_COLOC) &
                          POS <= (lead_pos_37 + REGION_WINDOW_COLOC)]
      if (nrow(fg) < 5) next
      fg[, se_calc := fifelse(ChiSquare_statistic > 0, abs(Effect_size) / sqrt(ChiSquare_statistic), NA_real_)]
      merged_pos <- merge(
        pqtl[, .(POS, EA.x = A1, OA.x = OMITTED, BETA_pqtl = BETA, SE_pqtl = SE, P_pqtl = P, EAF_pqtl = A1_FREQ)],
        fg[!is.na(se_calc), .(pos = as.integer(POS), EA.y = toupper(ALT), OA.y = toupper(REF),
                              BETA_fg = as.numeric(Effect_size), SE_fg = as.numeric(se_calc),
                              P_fg = as.numeric(Pvalue), EAF_fg = as.numeric(Allele_frequency),
                              N_gwas = ifelse(grepl("Glomeruli", ds_name), 522L, 613L))],
        by.x = "POS", by.y = "pos"
      )
    }

    if (!is.null(merged_pos) && nrow(merged_pos) >= 5) {
      res <- run_coloc_locus(merged_pos, pqtl$OBS_CT[1], ds_name, ds_type, prot_id, gene_sym, chr_name, lead_pos_37)
      if (!is.null(res)) summary_rows[[length(summary_rows) + 1L]] <- res
    }
  }
}

xlsx_out <- file.path(EQTL_COLOC_OUT, "Colocalization_pQTL_eQTL.xlsx")
writexl::write_xlsx(list(Coloc_Summary = rbindlist(summary_rows, fill = TRUE)), path = xlsx_out)
message("Saved pQTL-eQTL colocalization summary to: ", basename(xlsx_out))
