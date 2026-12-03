# ==============================================================================
# 04_pathway_magma/04_filter_and_cluster_pathways.R
#
# Manuscript Section:
#   Protein Quantitative Trait Loci analysis — Gene-set enrichment analysis of pQTLs
#
# Purpose:
#   Post-process significant MAGMA GSA pathways (per-protein FDR < 0.05):
#     1. Integrate lead pQTL association statistics from PLINK2 (lowest nominal
#        P-value per protein) to infer regulation direction from the sign of beta.
#     2. Exclude immunoglobulin genes (`^IG`) and restrict pathways to 5–500 genes.
#     3. Apply a Jaccard word-overlap filter (> 0.5) on pathway names (excluding
#        database prefixes and stop words) ranked by minimum P-value per database.
#     4. Select the top 10 non-redundant pathways per database/sub-collection and
#        assign them into the 14 biological functional groups (P1 to P14).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(ggrepel)
})

config_candidates <- c("config/config.R", "../config/config.R")
config_file <- config_candidates[file.exists(config_candidates)][1]
if (is.na(config_file)) stop("Cannot locate config/config.R.")
source(config_file)

ensure_dir(MAGMA_OUT_DIR)

FILE_GSA  <- file.path(MAGMA_OUT_DIR, "GSA_all_pQTLs_FDR.tsv")
FILE_LOC  <- file.path(PQTL_OUT_DIR,  "protein_gene_locations.csv")
FILE_PQTL <- file.path(PQTL_OUT_DIR,  "PROLONG_significant_pQTLs_GRCH37.csv")

# ==============================================================================
# 1. JACCARD WORD-OVERLAP REDUNDANCY FILTER (EXPORTED FOR UNIT / SMOKE TESTING)
# ==============================================================================
tokenize_pathway_words <- function(name) {
  name_clean <- gsub("^(BIOCARTA|GOBP|GOCC|GOMF|KEGG_MEDICUS_REFERENCE|KEGG_MEDICUS_VARIANT|KEGG_MEDICUS_PATHOGEN|KEGG_MEDICUS|KEGG|REACTOME|WP)_", "", name)
  name_clean <- gsub("^[A-Za-z0-9]+_", "", name_clean)
  name_clean <- gsub("_", " ", name_clean)
  words      <- unlist(strsplit(tolower(name_clean), "\\s+"))
  stop_words <- c("of", "to", "in", "by", "the", "and", "a", "an", "or", "with")
  setdiff(words[nzchar(words)], stop_words)
}

reduce_redundancy_jaccard <- function(pathways, p_values, threshold = 0.5) {
  ord             <- order(p_values)
  sorted_pathways <- pathways[ord]
  accepted        <- character(0)
  accepted_words  <- list()

  for (pw in sorted_pathways) {
    words        <- tokenize_pathway_words(pw)
    is_redundant <- FALSE
    if (length(accepted) > 0) {
      for (ref_w in accepted_words) {
        union_len <- length(union(words, ref_w))
        jaccard   <- if (union_len > 0) length(intersect(words, ref_w)) / union_len else 0
        if (jaccard > threshold) {
          is_redundant <- TRUE
          break
        }
      }
    }
    if (!is_redundant) {
      accepted       <- c(accepted, pw)
      accepted_words[[length(accepted_words) + 1L]] <- words
    }
  }
  accepted
}

# Curated functional group mapping (P1 to P14) defined in the manuscript
PATHWAY_CLUSTER_MAP <- c(
  "BIOCARTA_CPSF_PATHWAY"                                                              = 1L,
  "GOBP_LNCRNA_TRANSCRIPTION"                                                          = 1L,
  "GOBP_TRANSCRIPTION_PAUSING_BY_RNA_POLYMERASE_II"                                    = 1L,
  "GOMF_RNA_POLYMERASE_INHIBITOR_ACTIVITY"                                             = 1L,
  "REACTOME_ABORTIVE_ELONGATION_OF_HIV_1_TRANSCRIPT_IN_THE_ABSENCE_OF_TAT"             = 1L,
  "GOCC_TORC1_COMPLEX"                                                                 = 2L,
  "KEGG_MEDICUS_PATHOGEN_HPV_E7_TO_CELL_CYCLE_G1_S"                                    = 2L,
  "REACTOME_DOWNREGULATION_OF_ERBB4_SIGNALING"                                         = 2L,
  "REACTOME_NEGATIVE_REGULATION_OF_FLT3"                                               = 2L,
  "GOBP_NEGATIVE_REGULATION_OF_CHEMOKINE_MEDIATED_SIGNALING_PATHWAY"                   = 3L,
  "GOBP_RESPONSE_TO_INTERLEUKIN_3"                                                     = 3L,
  "KEGG_MEDICUS_REFERENCE_TLR7_8_9_IRF5_SIGNALING_PATHWAY"                             = 3L,
  "GOCC_MICROVESICLE"                                                                  = 4L,
  "GOMF_MEMBRANE_DESTABILIZING_ACTIVITY"                                               = 4L,
  "KEGG_MEDICUS_REFERENCE_BETA_OXIDATION_ACYL_COA_SYNTHESIS"                           = 4L,
  "REACTOME_METABOLISM_OF_PORPHYRINS"                                                  = 4L,
  "REACTOME_PLASMA_LIPOPROTEIN_REMODELING"                                             = 4L,
  "KEGG_MEDICUS_VARIANT_MUTATION_CAUSED_ABERRANT_SOD1_TO_PERK_ATF4_SIGNALING_PATHWAY"  = 5L,
  "GOBP_PURINE_NUCLEOSIDE_DIPHOSPHATE_BIOSYNTHETIC_PROCESS"                            = 6L,
  "GOBP_REGULATION_OF_SULFUR_METABOLIC_PROCESS"                                        = 6L,
  "GOMF_URIDYLYLTRANSFERASE_ACTIVITY"                                                  = 6L,
  "REACTOME_P2Y_RECEPTORS"                                                             = 6L,
  "REACTOME_PHOSPHATE_BOND_HYDROLYSIS_BY_NUDT_PROTEINS"                                = 6L,
  "GOMF_KINETOCHORE_BINDING"                                                           = 7L,
  "GOMF_LIPOPOLYSACCHARIDE_IMMUNE_RECEPTOR_ACTIVITY"                                   = 7L,
  "REACTOME_CARBOXYTERMINAL_POST_TRANSLATIONAL_MODIFICATIONS_OF_TUBULIN"               = 7L,
  "REACTOME_RELEASE_OF_APOPTOTIC_FACTORS_FROM_THE_MITOCHONDRIA"                        = 8L,
  "REACTOME_SMAC_XIAP_REGULATED_APOPTOTIC_RESPONSE"                                    = 8L,
  "DESCARTES_FETAL_LUNG_MEGAKARYOCYTES"                                                = 9L,
  "GOBP_REGULATION_OF_HEMATOPOIETIC_STEM_CELL_DIFFERENTIATION"                         = 9L,
  "HAY_BONE_MARROW_PLATELET"                                                           = 9L,
  "ZHENG_CORD_BLOOD_C4_PUTATIVE_EARLY_ERYTHROID_COMMITMENT"                            = 9L,
  "ZHENG_CORD_BLOOD_C8_PUTATIVE_LYMPHOID_PRIMED_MULTIPOTENT_PROGENITOR_2"              = 9L,
  "GOBP_TOXIN_CATABOLIC_PROCESS"                                                       = 10L,
  "CUI_DEVELOPING_HEART_COMPACT_ATRIAL_CARDIOMYOCYTE"                                  = 11L,
  "DESCARTES_FETAL_LUNG_STROMAL_CELLS"                                                 = 11L,
  "SU_HO_FOETAL_FEMUR_C1_RESTING_CHONDROCYTE"                                          = 11L,
  "SU_HO_FOETAL_FEMUR_C3_PROLIFERATING_CHONDROCYTE"                                    = 11L,
  "DESCARTES_MAIN_FETAL_GANGLION_CELLS"                                                = 12L,
  "DURANTE_ADULT_OLFACTORY_NEUROEPITHELIUM_PERICYTES"                                  = 12L,
  "HE_LIM_SUN_FETAL_LUNG_C0_EARLY_MESOTHELIAL_CELL"                                    = 12L,
  "HE_LIM_SUN_FETAL_LUNG_C7_TM4SF4_POS_PENK_POS_NEURON_CELL"                           = 12L,
  "ZHONG_PFC_MAJOR_TYPES_MICROGLIA"                                                    = 12L,
  "AIZARANI_LIVER_C30_HEPATOCYTES_4"                                                   = 13L,
  "GAUTAM_EYE_CORNEA_CONJUNCTIVAL_CELLS"                                               = 14L
)

CLUSTER_DESCRIPTIONS <- c(
  "1"  = "P1 - RNA processing & transcription",
  "2"  = "P2 - Cell cycle & growth factor signaling",
  "3"  = "P3 - Innate immunity & inflammation",
  "4"  = "P4 - Fatty acid & lipid/membrane metabolism",
  "5"  = "P5 - ER stress & UPR",
  "6"  = "P6 - Nucleotide metabolism & purinergic",
  "7"  = "P7 - Cytoskeletal organisation",
  "8"  = "P8 - Apoptosis & mitochondrial death",
  "9"  = "P9 - Haematopoietic cell development",
  "10" = "P10 - Detoxification & sulfur metabolism",
  "11" = "P11 - Fetal connective tissue & cardiac",
  "12" = "P12 - Fetal glial & neurovascular",
  "13" = "P13 - Hepatic parenchymal cells",
  "14" = "P14 - Ocular surface epithelium"
)

# ==============================================================================
# 2. MAIN PIPELINE EXECUTION (GUARDED SO HELPERS CAN BE SOURCED BY TESTS)
# ==============================================================================
if (sys.nframe() == 0L) {
  if (!file.exists(FILE_GSA))  stop("Missing MAGMA FDR table: ", FILE_GSA)
  if (!file.exists(FILE_LOC))  stop("Missing protein-gene coordinate map: ", FILE_LOC)
  if (!file.exists(FILE_PQTL)) stop("Missing annotated pQTL summary file: ", FILE_PQTL)

  df_gsa  <- fread(FILE_GSA)
  df_loc  <- fread(FILE_LOC)
  df_pqtl <- fread(FILE_PQTL)

  # Lead pQTL per protein (lowest nominal association P-value) for regulation direction
  lead_snps <- df_pqtl %>%
    group_by(PROTEIN_ID) %>%
    slice_min(order_by = P, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(PROTEIN_ID, Lead_SNP_Beta = BETA)

  df_merged <- df_gsa %>%
    left_join(df_loc %>% distinct(Protein_ID, .keep_all = TRUE), by = c("PROTEIN" = "Protein_ID")) %>%
    left_join(lead_snps, by = c("PROTEIN" = "PROTEIN_ID")) %>%
    mutate(
      UniProt_Gene    = ifelse(is.na(Gene) | Gene == "", PROTEIN, Gene),
      pQTL_Regulation = case_when(
        is.na(Lead_SNP_Beta) ~ "No significant pQTL",
        Lead_SNP_Beta > 0    ~ "Positive",
        Lead_SNP_Beta < 0    ~ "Negative"
      )
    ) %>%
    # 1. Exclude immunoglobulin genes and restrict pathway size to 5-500 genes
    filter(!grepl("^IG", UniProt_Gene, ignore.case = TRUE)) %>%
    filter(NGENES >= 5 & NGENES <= 500) %>%
    group_by(DATABASE, VARIABLE, UniProt_Gene) %>%
    slice_min(order_by = P, n = 1, with_ties = FALSE) %>%
    ungroup()

  # 2. Rank by minimum P-value per database and remove Jaccard > 0.5 redundant pathways
  unique_pathways <- df_merged %>%
    group_by(DATABASE, VARIABLE) %>%
    summarise(min_P = min(P, na.rm = TRUE), .groups = "drop")

  selected_pathways <- character(0)
  for (db in unique(unique_pathways$DATABASE)) {
    db_sub           <- unique_pathways %>% filter(DATABASE == db)
    non_redundant_pw <- reduce_redundancy_jaccard(db_sub$VARIABLE, db_sub$min_P, threshold = 0.5)
    selected_pathways <- c(selected_pathways, head(non_redundant_pw, 10))
  }

  # 3. Annotate functional clusters (P1 to P14) and export
  df_selected <- df_merged %>%
    filter(VARIABLE %in% selected_pathways) %>%
    mutate(
      Prefix          = sub("_.*", "", VARIABLE),
      Cluster_Num     = unname(PATHWAY_CLUSTER_MAP[VARIABLE]),
      Cluster_ID      = ifelse(is.na(Cluster_Num), NA_character_, paste0("P", Cluster_Num)),
      Cluster_Label   = unname(CLUSTER_DESCRIPTIONS[as.character(Cluster_Num)]),
      MinusLog10FDR   = -log10(FDR)
    ) %>%
    arrange(Cluster_Num, FDR)

  out_tsv <- file.path(MAGMA_OUT_DIR, "MAGMA_GSA_NonRedundant_Clustered_P1_P14.tsv")
  fwrite(as.data.table(df_selected), out_tsv, sep = "\t")
  message(sprintf("Exported %d enriched protein-pathway associations across %d non-redundant pathways to %s",
                  nrow(df_selected), length(unique(df_selected$VARIABLE)), basename(out_tsv)))
}
