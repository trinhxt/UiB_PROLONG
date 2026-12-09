# UiB_PROLONG

Analysis scripts for method section in manuscript: High throughput proteomics and genetic mapping unravel unified mechanism of protection from vascular complications in long-term type 1 diabetes. Analysis includes plasma proteomics, protein quantitative trait loci (pQTL) mapping, MAGMA pathway enrichment, Mendelian randomization, Bayesian colocalization, and tissue cis-eQTL enrichment in the PROLONG type 1 diabetes (T1D) cohort (n = 160: 115 non-progressors with >30 years T1D duration without major vascular complications and 45 rapid progressors who developed complications within 25 years of onset).

## Scripts used in method sections

| Method section | Scripts | Summary of analysis |
| :--- | :--- | :--- |
| Proteomics data analysis: Protein identification | <sub><code>01_proteomics/</code></sub><br/><sub>└─&nbsp;<code>01_load_diann.R</code></sub> | Filtering of DIA-NN (v2.3.2) protein-group output (1% precursor and protein-group FDR against UniProt 2026_02 and cRAP 2019-04), removal of cRAP contaminants, and per-sample aggregation across Proteograph XT nanoparticle fractions NPA and NPB by maximum intensity. |
| Proteomics data analysis: Differential expression | <sub><code>01_proteomics/</code></sub><br/><sub>└─&nbsp;<code>02_differential_expression_limma.R</code></sub> | Variance stabilizing normalization (`vsn` v3.78.1) without missing-value imputation, `meanSdPlot` slope check, linear modeling in `limma` (v3.66.0) adjusting for study site, sex, and age (`eBayes` with `trend = TRUE, robust = TRUE`), BH FDR < 0.05, and pairwise Student's t-tests. |
| Integration of clinical and metabolic phenotypes | <sub><code>02_clinical_integration/</code></sub><br/><sub>└─&nbsp;<code>01_proteomics_clinical_associations.R</code></sub> | Per-protein, per-biomarker regressions on VSN-normalized intensities (minimum 5 paired observations): linear regression for continuous metabolic, lipid, hepatic, and cytokine traits (`eGDR`, `HSI`, `FLI`, `TG/HDL`, etc.) and Wald logistic regression for binary traits (`sex`, `GADA`, `hypertension`, `smoking`), with global and per-biomarker BH FDR correction. |
| pQTL: Genome-wide association analysis | <sub><code>03_pQTL/</code></sub><br/><sub>├─&nbsp;<code>00_filter_imputation_info.sh</code></sub><br/><sub>├─&nbsp;<code>01_prepare_pheno_covariates.R</code></sub><br/><sub>├─&nbsp;<code>02_run_gwas_plink.sh</code></sub><br/><sub>└─&nbsp;<code>03_merge_and_qc_gwas.sh</code></sub> | Post-imputation filtering (`INFO/R2 > 0.4`, HRC r1.1 2016 EUR), log10 and Z-score transformation of protein abundances, covariate formatting (`sex`, `age at visit`, `source`, `progression status`), autosomal dosage regressions (`MAF > 0.05`, individual missingness `< 0.05`, genotype missingness `< 0.01`, HWE `P > 1e-6`), and genomic inflation ($\lambda_{\text{GC}}$) calculation. |
| pQTL: Protein-gene mapping and independent signals | <sub><code>03_pQTL/</code></sub><br/><sub>├─&nbsp;<code>04_map_protein_to_genes_GRCh37.R</code></sub><br/><sub>├─&nbsp;<code>05_classify_cis_trans.R</code></sub><br/><sub>└─&nbsp;<code>06_ld_clumping.R</code></sub> | Ensembl GRCh37 coordinate mapping via `biomaRt` (Swiss-Prot, TrEMBL with isoform stripping, and HGNC/synonym rescue) under a one-to-one locus rule; cis (+/-1 Mb of gene body), trans, and unmapped classification; per-protein LD clumping in PLINK v1.9 against 1000G Phase 3 EUR (cis: 1000 kb, $r^2 < 0.1$, $P < 10^{-5}$; trans: 250 kb, $r^2 < 0.1$, $P < 5 \times 10^{-8}$). |
| Gene-set enrichment analysis of pQTLs | <sub><code>04_pathway_magma/</code></sub><br/><sub>├─&nbsp;<code>01_magma_gene_analysis.sh</code></sub><br/><sub>├─&nbsp;<code>02_magma_geneset_analysis.sh</code></sub><br/><sub>├─&nbsp;<code>03_compute_per_protein_fdr.py</code></sub><br/><sub>└─&nbsp;<code>04_filter_and_cluster_pathways.R</code></sub> | Competitive gene-set regression in MAGMA (v1.10) on MSigDB v2026.1 (`C2.CP`, `C5.GO`, `C8`), per-protein BH FDR < 0.05 within each database, lead-SNP beta sign annotation from PLINK2, immunoglobulin exclusion, 5-500 gene-set size restriction, Jaccard word-overlap filtering (>0.5), and grouping of top 10 non-redundant pathways per database into 14 functional clusters (P1-P14). |
| Mendelian randomization | <sub><code>05_mendelian_randomization/</code></sub><br/><sub>├─&nbsp;<code>01_liftover_GRCh37_to_GRCh38.R</code></sub><br/><sub>├─&nbsp;<code>02_select_and_clump_instruments.R</code></sub><br/><sub>├─&nbsp;<code>03a_run_MR_public_GWAS.R</code></sub><br/><sub>└─&nbsp;<code>03b_run_MR_tissue_eQTL.R</code></sub> | Cis-pQTL instrument selection ($P < 5 \times 10^{-8}$, $F = (\beta/\text{SE})^2 \ge 10$, excluding immunoglobulins and HLA `chr6:28.4-33.4 Mb`), 1000G EUR clumping (`ieugwasr`, $r^2 < 0.001$, 10 Mb window; +/-1 Mb physical fallback), `rtracklayer` liftOver, allele/strand alignment with `TwoSampleMR` (v0.7.6, `action = 1`), Wald / FE-IVW / RE-IVW (when Cochran's Q $P < 0.05$) / MR-Egger / weighted median / weighted mode estimators, selective `MR-PRESSO` (1000 permutations), leave-one-out, and Steiger tests across public GWAS and tissue eQTLs. |
| Bayesian colocalization | <sub><code>06_colocalization/</code></sub><br/><sub>├─&nbsp;<code>01_coloc_pQTL_GWAS.R</code></sub><br/><sub>└─&nbsp;<code>02_coloc_pQTL_eQTL.R</code></sub> | Colocalization within +/-100 kb of lead variants (excluding MHC `chr6:25-34 Mb`) using `coloc` (v5.2.3; $p_1 = 10^{-4}, p_2 = 10^{-4}, p_{12} = 10^{-5}$, exposure `sdY = 1.0`, $p_{12}$ sensitivity sweep $10^{-6}$ to $5 \times 10^{-4}$, 1000G EUR EAF imputation for eQTLs) and multi-signal `susieR` (v0.14.2; `runsusie` with $L = 10$, up to 50,000 iterations, and `coloc.susie` on sign-aligned 1000G EUR LD matrices; $\text{PP.H4} > 0.80$). |
| Tissue cis-eQTL enrichment | <sub><code>07_eQTL_enrichment/</code></sub><br/><sub>├─&nbsp;<code>01_gtex_eqtl_enrichment.py</code></sub><br/><sub>├─&nbsp;<code>02_combined_eqtl_enrichment.py</code></sub><br/><sub>├─&nbsp;<code>03_powermatched_enrichment.py</code></sub><br/><sub>└─&nbsp;<code>04_mhc_hla_enrichment.py</code></sub> | One-sided upper-tail hypergeometric enrichment of PROLONG GRCh38 cis-pQTL variants (`15,916` unique autosomal variants) across 17 human tissue cis-eQTL datasets (13 GTEx v8 tissues plus Broadaway 2024 liver, Brotman 2025 adipose, and Liu 2025 kidney tubule and glomeruli ASE maps; orientation-agnostic GRCh38 SNV matching with UCSC `hg19ToHg38` liftover; `P < 5e-8` default or optional two-pass BH `FDR < 0.01` for marginal studies), top-K size-matched enrichment ($K = 76,365$, matching GTEx kidney cortex) under a shared background universe (`3,600,911` variants; Bonferroni $P < 0.05/17$), strongest GTEx tissue per variant, and extended MHC/HLA (`chr6:28.5-33.5 Mb`) background versus MR-causal eGene summaries. |

## Directory layout

```text
UiB_PROLONG/
├── config/
│   ├── config.R
│   └── config.sh
├── 01_proteomics/
│   ├── 01_load_diann.R
│   └── 02_differential_expression_limma.R
├── 02_clinical_integration/
│   └── 01_proteomics_clinical_associations.R
├── 03_pQTL/
│   ├── 00_filter_imputation_info.sh
│   ├── 01_prepare_pheno_covariates.R
│   ├── 02_run_gwas_plink.sh
│   ├── 03_merge_and_qc_gwas.sh
│   ├── 04_map_protein_to_genes_GRCh37.R
│   ├── 05_classify_cis_trans.R
│   └── 06_ld_clumping.R
├── 04_pathway_magma/
│   ├── 01_magma_gene_analysis.sh
│   ├── 02_magma_geneset_analysis.sh
│   ├── 03_compute_per_protein_fdr.py
│   └── 04_filter_and_cluster_pathways.R
├── 05_mendelian_randomization/
│   ├── 01_liftover_GRCh37_to_GRCh38.R
│   ├── 02_select_and_clump_instruments.R
│   ├── 03a_run_MR_public_GWAS.R
│   └── 03b_run_MR_tissue_eQTL.R
├── 06_colocalization/
│   ├── 01_coloc_pQTL_GWAS.R
│   └── 02_coloc_pQTL_eQTL.R
├── 07_eQTL_enrichment/
│   ├── 01_gtex_eqtl_enrichment.py
│   ├── 02_combined_eqtl_enrichment.py
│   ├── 03_powermatched_enrichment.py
│   └── 04_mhc_hla_enrichment.py
├── docs/
│   └── DATA_DICTIONARY.md
├── CITATION.cff
└── LICENSE
```

## Software and reference datasets

Raw DIA files were quantified in DIA-NN (v2.3.2 Academia). Downstream statistical analyses use R (v4.5.3) and Python (>=3.9 with `numpy`, `pandas`, `scipy`, `openpyxl`, and `pyliftover`), alongside `bcftools`, PLINK v2.0 (dosage linear models), PLINK v1.90b6.10 (LD clumping and correlation matrices), and MAGMA v1.10.

Required R packages: `data.table`, `dplyr`, `tidyr`, `stringr`, `glue`, `openxlsx`, `writexl`, `limma` (v3.66.0), `vsn` (v3.78.1), `biomaRt`, `GenomicRanges`, `rtracklayer`, `Rsamtools`, `ieugwasr`, `TwoSampleMR` (v0.7.6), `MRPRESSO` (v1.0), `coloc` (v5.2.3), and `susieR` (v0.14.2).

External reference files placed under `$PROLONG_REF_DIR` include the UniProt human reference database (release 2026_02) with cRAP (April 2019), the 1000 Genomes Phase 3 EUR PLINK binary reference panel (GRCh37), UCSC `hg19ToHg38.over.chain`, MAGMA `NCBI37.3.gene.loc`, MSigDB v2026.1 Entrez GMT collections (`c2.cp`, `c5.go`, `c8.all`), public European GWAS summary statistics, and tissue eQTL summary statistics from GTEx v8 (Aguet et al., *Science* 2020), adipose tissue (Brotman et al., *Nat. Genet.* 2025), liver (Broadaway et al., *Am. J. Hum. Genet.* 2024), and kidney glomeruli and tubules (Liu et al., *Science* 2025).

## Usage

Set input, reference, and output paths via environment variables before running each step in order:

```bash
export PROLONG_DATA_DIR="/path/to/cohort_data"
export PROLONG_REF_DIR="/path/to/reference_data"
export PROLONG_OUT_DIR="/path/to/output"
export PLINK2_BIN="plink2"
export PLINK19_BIN="plink"
export MAGMA_BIN="magma"

# 1. Proteomics processing and differential expression
Rscript 01_proteomics/01_load_diann.R
Rscript 01_proteomics/02_differential_expression_limma.R

# 2. Clinical and metabolic associations
Rscript 02_clinical_integration/01_proteomics_clinical_associations.R

# 3. pQTL GWAS, gene annotation, and clumping
bash 03_pQTL/00_filter_imputation_info.sh
Rscript 03_pQTL/01_prepare_pheno_covariates.R
bash 03_pQTL/02_run_gwas_plink.sh
bash 03_pQTL/03_merge_and_qc_gwas.sh
Rscript 03_pQTL/04_map_protein_to_genes_GRCh37.R
Rscript 03_pQTL/05_classify_cis_trans.R
Rscript 03_pQTL/06_ld_clumping.R

# 4. MAGMA gene-set analysis and pathway clustering
bash 04_pathway_magma/01_magma_gene_analysis.sh
bash 04_pathway_magma/02_magma_geneset_analysis.sh
Rscript 04_pathway_magma/04_filter_and_cluster_pathways.R

# 5. Mendelian randomization
Rscript 05_mendelian_randomization/01_liftover_GRCh37_to_GRCh38.R
Rscript 05_mendelian_randomization/02_select_and_clump_instruments.R
Rscript 05_mendelian_randomization/03a_run_MR_public_GWAS.R
Rscript 05_mendelian_randomization/03b_run_MR_tissue_eQTL.R

# 6. Bayesian colocalization
Rscript 06_colocalization/01_coloc_pQTL_GWAS.R
Rscript 06_colocalization/02_coloc_pQTL_eQTL.R

# 7. Tissue cis-eQTL enrichment and MHC/HLA summaries
python3 07_eQTL_enrichment/01_gtex_eqtl_enrichment.py
python3 07_eQTL_enrichment/02_combined_eqtl_enrichment.py
python3 07_eQTL_enrichment/03_powermatched_enrichment.py
python3 07_eQTL_enrichment/04_mhc_hla_enrichment.py
```

## Data availability

The PROLONG study was approved by the Regional Ethics Review Board, Department 1, Lund, Sweden (Dnr 777/2009) and the Capital Region Ethics Committee, Hillerod, Denmark (Dnr H-2-2013-073). Under Swedish and Danish regulatory requirements and General Data Protection Regulation, individual-level clinical, proteomic, and genotype data cannot be deposited in a public repository. Expected file formats and column definitions for cohort inputs are documented in [`docs/DATA_DICTIONARY.md`](docs/DATA_DICTIONARY.md).
