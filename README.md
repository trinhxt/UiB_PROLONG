# PROLONG Multi-Omics Protection Mapping Pipeline

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Analysis code supporting the manuscript on deep plasma proteomics, protein quantitative trait loci (pQTLs), pathway enrichment, Mendelian randomization, and Bayesian colocalization in long-standing type 1 diabetes (T1D) participants from the **PROLONG** (Protective Genetic and Non-genetic Factors in Diabetic Complications) cohort (*N* = 160: 115 non-progressors with >30 years T1D duration without major vascular complications and 45 rapid progressors developing complications within 25 years of onset).

---

## Manuscript Methods-to-Code Crosswalk

Every analytical subsection in the manuscript **Methods** maps directly to a dedicated, self-contained module in this repository:

| Manuscript *Methods* Subsection | Script(s) | Key Methodological Specifications |
| :--- | :--- | :--- |
| **Proteomics data analysis — Protein Identification** | `01_proteomics/01_load_diann.R` | DIA-NN (v2.3.2 Academia) precursor/protein-group 1% FDR; UniProt (2026_02) + cRAP (2019-04) contaminant exclusion; NPA & NPB nanoparticle fraction aggregation by maximum intensity (`max_keep_na`); post-collapse all-NA exclusion. |
| **Proteomics data analysis — Differential expression analysis** | `01_proteomics/02_differential_expression_limma.R` | Variance Stabilizing Normalization (`vsn` v3.78.1) without imputation; `meanSdPlot` homoscedasticity slope check; `limma` (v3.66.0) linear model `~ 0 + Condition + StudySite + Sex + Age` (`log2FC > 0` = higher in non-progressors); `eBayes(trend = TRUE, robust = TRUE)`; BH FDR < 0.05; naive pairwise *t*-test reference. |
| **Integration of Clinical and Metabolic Phenotypes** | `02_clinical_integration/01_proteomics_clinical_associations.R` | VSN-normalized intensities regressed per protein-biomarker pair (min *N* ≥ 5 pairwise complete observations): simple linear regression (*t*-test) for continuous metabolic/lipid/hepatic/cytokine markers (`eGDR`, `HSI`, `FLI`, `TG/HDL`, etc.) and Wald logistic regression for binary traits (`Sex`, `GADA+`, `Hypertension`, `Smoking`); global and per-biomarker BH FDR. |
| **pQTL — Genome-Wide Association Analysis** | `03_pQTL/00_filter_imputation_info.sh`<br/>`03_pQTL/01_prepare_pheno_covariates.R`<br/>`03_pQTL/02_run_gwas_plink.sh`<br/>`03_pQTL/03_merge_and_qc_gwas.sh` | HRC r1.1 2016 EUR imputation filter (`INFO/R2 > 0.4`); `log10` + *Z*-score phenotype normalization; covariates (`sex`, `age at visit`, numeric `source` site, `progression status` 1/2) with QR rank/VIF validation; autosomal dosage GWAS (`--maf 0.05 --mind 0.05 --geno 0.01 --hwe 1e-6`); per-protein $\lambda_{\text{GC}}$ QC. |
| **pQTL — Protein–Gene Mapping & Independent Signals** | `03_pQTL/04_map_protein_to_genes_GRCh37.R`<br/>`03_pQTL/05_classify_cis_trans.R`<br/>`03_pQTL/06_ld_clumping.R` | Hierarchical `biomaRt` Ensembl GRCh37 mapping (Swiss-Prot → TrEMBL with isoform stripping → HGNC/synonym rescue) enforcing a strict one-to-one locus rule; *cis* (±1 Mb of gene body), *trans*, and *unmapped* classification; 1000G Phase 3 EUR PLINK v1.9 LD clumping (*cis*: 1000 kb, $r^2 < 0.1$, $P < 10^{-5}$; *trans*: 250 kb, $r^2 < 0.1$, $P < 5 \times 10^{-8}$). |
| **Gene-set enrichment analysis of pQTLs** | `04_pathway_magma/01_magma_gene_analysis.sh`<br/>`04_pathway_magma/02_magma_geneset_analysis.sh`<br/>`04_pathway_magma/03_compute_per_protein_fdr.py`<br/>`04_pathway_magma/04_filter_and_cluster_pathways.R` | Competitive MAGMA (v1.10) gene-set regression across MSigDB v2026.1 (`C2.CP`, `C5.GO`, `C8`); per-protein BH FDR < 0.05 within each database; lead-SNP $\beta$ sign integration; immunoglobulin exclusion, 5–500 gene-set size filter, Jaccard word-overlap (>0.5) de-duplication, top 10 non-redundant pathways per database clustered into 14 functional groups (`P1`–`P14`). |
| **Mendelian Randomization** | `05_mendelian_randomization/01_liftover_GRCh37_to_GRCh38.R`<br/>`05_mendelian_randomization/02_select_and_clump_instruments.R`<br/>`05_mendelian_randomization/03a_run_MR_public_GWAS.R`<br/>`05_mendelian_randomization/03b_run_MR_tissue_eQTL.R` | *cis*-pQTL instruments ($P < 5 \times 10^{-8}$, $F = (\beta/\text{SE})^2 \ge 10$, excluding immunoglobulins and HLA `chr6:28.4–33.4 Mb`), 1000G EUR clumping (`ieugwasr`, $r^2 < 0.001$, 10 Mb window; ±1 Mb fallback), `rtracklayer` liftOver, strand/complement alignment + `TwoSampleMR` (v0.7.6, `action = 1`), adaptive Wald / FE-IVW / RE-IVW (Cochran's *Q* $P < 0.05$) / MR-Egger / Weighted Median / Weighted Mode, selective `MR-PRESSO` (1000 permutations), Leave-one-out & Steiger directionality, and 3-tier multiple testing control across public GWAS and tissue eQTLs (GTEx v8, Brotman 2025, Broadaway 2024, Liu/Susztak 2025). |
| **Bayesian Colocalization** | `06_colocalization/01_coloc_pQTL_GWAS.R`<br/>`06_colocalization/02_coloc_pQTL_eQTL.R` | ±100 kb window around lead SNP (excluding MHC `chr6:25–34 Mb`); `coloc` (v5.2.3) `coloc.abf` ($p_1 = 10^{-4}, p_2 = 10^{-4}, p_{12} = 10^{-5}$; `sdY = 1.0` for exposure; $p_{12}$ sweep $10^{-6}$–$5 \times 10^{-4}$; 1000G EUR EAF imputation for eQTLs) and multi-signal `susieR` (v0.14.2) `runsusie` ($L = 10$, up to 50,000 iterations) + `coloc.susie` on sign-aligned 1000G EUR LD matrices ($\text{PP.H4} > 0.80$). |

---

## Repository Structure

```text
UiB_PROLONG/
├── config/
│   ├── config.R                                    # Centralized R path & binary configuration
│   └── config.sh                                   # Centralized Bash path & binary configuration
├── 01_proteomics/
│   ├── 01_load_diann.R                             # DIA-NN filtering, cRAP removal & NPA/NPB max collapse
│   └── 02_differential_expression_limma.R          # VSN normalization, meanSdPlot QC & limma eBayes DEPs
├── 02_clinical_integration/
│   └── 01_proteomics_clinical_associations.R       # Linear & Wald logistic biomarker regression models
├── 03_pQTL/
│   ├── 00_filter_imputation_info.sh                # Post-imputation INFO/R2 > 0.4 VCF filter
│   ├── 01_prepare_pheno_covariates.R               # Log10 + Z-score phenotypes & full-rank covariate checks
│   ├── 02_run_gwas_plink.sh                        # Autosomal dosage GWAS with MAF/HWE/missingness QC
│   ├── 03_merge_and_qc_gwas.sh                     # Lambda_GC inflation QC & candidate hit merging
│   ├── 04_map_protein_to_genes_GRCh37.R            # Hierarchical biomaRt GRCh37 1-to-1 gene mapping
│   ├── 05_classify_cis_trans.R                     # Cis (+/- 1 Mb), Trans & Unmapped classification
│   └── 06_ld_clumping.R                            # Per-protein 1000G EUR cis/trans LD clumping
├── 04_pathway_magma/
│   ├── 01_magma_gene_analysis.sh                   # MAGMA v1.10 SNP annotation & gene-level testing
│   ├── 02_magma_geneset_analysis.sh                # Competitive GSA across MSigDB C2.CP, C5.GO, C8
│   ├── 03_compute_per_protein_fdr.py               # Per-protein Benjamini-Hochberg FDR < 0.05 filter
│   └── 04_filter_and_cluster_pathways.R            # Ig/size filter, Jaccard > 0.5 & P1-P14 clustering
├── 05_mendelian_randomization/
│   ├── 01_liftover_GRCh37_to_GRCh38.R              # UCSC liftOver & biomaRt GRCh38 gene re-annotation
│   ├── 02_select_and_clump_instruments.R           # Cis instrument selection, HLA exclusion & LD clumping
│   ├── 03a_run_MR_public_GWAS.R                    # Two-sample MR & sensitivity suite against public GWAS
│   └── 03b_run_MR_tissue_eQTL.R                    # Two-sample MR against GTEx, Adipose, Liver & Kidney eQTLs
├── 06_colocalization/
│   ├── 01_coloc_pQTL_GWAS.R                        # Single- & SuSiE multi-signal coloc (pQTL - GWAS)
│   └── 02_coloc_pQTL_eQTL.R                        # Single- & SuSiE multi-signal coloc (pQTL - eQTL)
├── docs/
│   └── DATA_DICTIONARY.md                          # Input file schemas & variable definitions (no PII)
├── scripts/
│   └── security_audit.R                            # Automated pre-commit PII, data & credential scanner
├── tests/
│   └── run_synthetic_smoke_test.R                  # End-to-end verification on simulated synthetic data
├── CITATION.cff
└── LICENSE
```

---

## Software Environment & Public Reference Datasets

### Core Software & R Packages
- **Proteomics quantification:** DIA-NN `v2.3.2 Academia`
- **Statistical computing:** R `v4.5.3` (compatible with R `>= 4.4`) & Python `>= 3.9` (`numpy`, `pandas`)
- **Bioconductor / CRAN / GitHub R packages:**
  - `limma` (`v3.66.0`), `vsn` (`v3.78.1`), `biomaRt`, `GenomicRanges`, `rtracklayer`, `Rsamtools`
  - `TwoSampleMR` (`v0.7.6`), `MRPRESSO` (`v1.0`), `ieugwasr`, `coloc` (`v5.2.3`), `susieR` (`v0.14.2`)
  - `data.table`, `dplyr`, `tidyr`, `stringr`, `glue`, `ggplot2`, `ggrepel`, `openxlsx`, `writexl`
- **Command-line genomics tools:** `bcftools`, `PLINK v2.0` (dosage GLM), `PLINK v1.90b6.10` (LD clumping & LD matrices), `MAGMA v1.10`

### Public Reference Panels & Outcome Datasets
1. **Protein & Contaminant Databases:** UniProt human reference proteome (`release 2026_02`) and cRAP (`April 2019`).
2. **LD Reference & Liftover:** 1000 Genomes Project Phase 3 European (`EUR`) PLINK binary reference panel (GRCh37) and UCSC `hg19ToHg38.over.chain`.
3. **Pathway Gene Sets:** MSigDB `v2026.1.Hs` Entrez GMT collections (`c2.cp`, `c5.go`, `c8.all`) and MAGMA `NCBI37.3.gene.loc`.
4. **Public eQTL & GWAS Summary Statistics:**
   - GTEx Consortium v8 (*Science* 2020)
   - Adipose eQTL meta-analysis — Brotman et al. (*Nat. Genet.* 2025)
   - Liver eQTL meta-analysis — Broadaway et al. (*Am. J. Hum. Genet.* 2024)
   - Kidney Glomeruli & Tubule eQTLs — Liu / Susztak et al. (*Science* 2025)

---

## Data Availability & Patient Privacy (Ethics / GDPR)

The PROLONG study was approved by the Regional Ethics Review Board, Department 1, Lund, Sweden (**Dnr 777/2009**) and the Capital Region Ethics Committee, Hillerød, Denmark (**Dnr H-2-2013-073**). In accordance with Swedish and Danish national legislation, ethical approvals, and the EU General Data Protection Regulation (GDPR), **individual-level clinical phenotypes, raw mass spectrometry files, and individual-level genotypes are restricted and are never stored in this repository**.

To support transparent peer review and reproducibility without exposing participant data:
1. Full schemas, variable codings, and expected file layouts are documented in [`docs/DATA_DICTIONARY.md`](docs/DATA_DICTIONARY.md).
2. A self-contained synthetic data test (`tests/run_synthetic_smoke_test.R`) allows reviewers to execute and verify core normalization, differential abundance, clinical association, phenotype preparation, and pathway filtering logic immediately on simulated data.

---

## Reproducing the Pipeline

### 1. Run Synthetic Smoke Test (No Restricted Data Required)
```bash
Rscript tests/run_synthetic_smoke_test.R
```

### 2. Full Pipeline Execution (Authorized Secure Environment)
Configure paths via environment variables (no edits to tracked code required):
```bash
export PROLONG_DATA_DIR="/secure/path/to/prolong_inputs"
export PROLONG_REF_DIR="/secure/path/to/public_references"
export PROLONG_OUT_DIR="/secure/path/to/pipeline_outputs"
export PLINK2_BIN="plink2"
export PLINK19_BIN="plink"
export MAGMA_BIN="magma"

# Module 01: Proteomics processing & differential expression
Rscript 01_proteomics/01_load_diann.R
Rscript 01_proteomics/02_differential_expression_limma.R

# Module 02: Clinical & metabolic phenotype integration
Rscript 02_clinical_integration/01_proteomics_clinical_associations.R

# Module 03: pQTL GWAS, GRCh37 gene mapping & LD clumping
bash 03_pQTL/00_filter_imputation_info.sh
Rscript 03_pQTL/01_prepare_pheno_covariates.R
bash 03_pQTL/02_run_gwas_plink.sh
bash 03_pQTL/03_merge_and_qc_gwas.sh
Rscript 03_pQTL/04_map_protein_to_genes_GRCh37.R
Rscript 03_pQTL/05_classify_cis_trans.R
Rscript 03_pQTL/06_ld_clumping.R

# Module 04: MAGMA competitive gene-set enrichment & P1-P14 clustering
bash 04_pathway_magma/01_magma_gene_analysis.sh
bash 04_pathway_magma/02_magma_geneset_analysis.sh
Rscript 04_pathway_magma/04_filter_and_cluster_pathways.R

# Module 05: Two-sample Mendelian Randomization
Rscript 05_mendelian_randomization/01_liftover_GRCh37_to_GRCh38.R
Rscript 05_mendelian_randomization/02_select_and_clump_instruments.R
Rscript 05_mendelian_randomization/03a_run_MR_public_GWAS.R
Rscript 05_mendelian_randomization/03b_run_MR_tissue_eQTL.R

# Module 06: Single- and Multi-Signal (SuSiE) Bayesian Colocalization
Rscript 06_colocalization/01_coloc_pQTL_GWAS.R
Rscript 06_colocalization/02_coloc_pQTL_eQTL.R
```
