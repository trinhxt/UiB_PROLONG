# Data dictionary

Expected file formats and column names for cohort inputs in `$PROLONG_DATA_DIR` and public reference datasets in `$PROLONG_REF_DIR`. No participant-level records or identifiers are stored in this repository.

## Cohort inputs (`$PROLONG_DATA_DIR`)

### `report.pg_matrix.tsv`
Tab-delimited protein-group matrix exported from DIA-NN (v2.3.2, 1% precursor and protein-group FDR). Columns 1-6 contain protein annotations (`Protein.Group`, `Protein.Ids`, `Protein.Names`, `Genes`, `First.Protein.Description`, `N.Proteotypic.Sequences`), where `cRAP-*` entries mark contaminant proteins removed prior to normalization. Columns 7 onward contain raw MS run intensities across 344 DIA files (320 NPA/NPB nanoparticle runs from 160 study samples and 24 QC/blank runs), with missing values coded as `NA`.

### `Metadata-seer.csv`
Comma-delimited mapping between Proteograph XT nanoparticle MS runs and de-identified study samples:

| Column | Type | Description |
| :--- | :--- | :--- |
| `MS_file_name` | character | Raw DIA file name (matched by base name without extension) |
| `Sample ID` | character | De-identified participant identifier |
| `Condition` | character | `"non-progressors"` (n = 115) or `"progressors"` (n = 45) |
| `custom_StudySite` | character | Recruiting center cohort (`Sweden` or `Denmark`) |
| `custom_sex` | integer | Biological sex (`1` = male, `2` = female) |
| `Age` | numeric | Age at study visit (years) |
| `Plate` | character | Assay plate identifier |

### `PROLONG_case_controlData.txt`
Tab-delimited covariate table for PLINK association analyses containing `PROLONGID` (formatted as `IID = <ID>_<ID>` to match VCF sample headers), `SEX` (`1` = male, `2` = female), `SOURCE` (recoded to numeric factor), `AGEatVisit` (years), `ProgType` (`"non"` recoded to `1`, `"progressors"` recoded to `2`), and `HBA1C` (mmol/mol).

### `PROLONG_characteristics.xlsx` and `Column-labels.xlsx`
Subject-phenotype workbook (`Sheet 1`) paired with column category annotations in `Column-labels.xlsx` (`Column`, `Marker`). Continuous variables tested by linear regression cover targeted metabolites (`Alanine`, `Glu`, `Gln`, `Serine`, `Glycine`, `AOHBut`, `BOHBut`, `GlyA`, `Gly3P`, `Atoc`, `Mannose`, `Lactate`, `Pyruvate`, `Glycerol`, `NEFA`), lipids and glycemic markers (`CHOL`, `HDL`, `LDL`, `TRIGL`, `FPGLUC`, `HBA1C`, `HBA1Cpercentage`, `CPEPT`, `Glucagon`, `IGF1`, `IGFBP1`, `APOC3`), liver enzymes (`ALAT`, `ASAT`, `GGT`), cytokines/chemokines (`Eotaxin`, `IFN-a`, `IL-2R`, `MCP-1`), and clinical/metabolic indices (`eGDR`, `HSI`, `FLI`, `TGHDL`, `eGFRcalc`, `BMI`, `WAIST`, `HIP`, sitting and standing blood pressures). Binary variables tested by logistic regression are `custom_sex` (`0` = male, `1` = female), `GADApositive` (`0` = no, `1` = yes), `HYPERTENSION` (`0`/`1`), and `SMOKE` (`0`/`1`).

### `genotype_imputed_R2_0.4/chr{1..22}.dose.vcf.gz`
Bgzipped, Tabix-indexed autosomal VCF files imputed on the Michigan Imputation Server against the HRC r1.1 2016 European reference panel (GRCh37) and filtered to `INFO/R2 > 0.4` with dosage field `DS`.

## Reference inputs (`$PROLONG_REF_DIR`)

| Path | Description |
| :--- | :--- |
| `UniProt_idmapping_BLAST.tsv` | UniProt (2026_02) mapping file (`From`, `Reviewed`, `Protein names`, `Gene Names`, `Length`) |
| `1000G_EUR/EUR.{bed,bim,fam}` | 1000 Genomes Phase 3 European PLINK reference panel (GRCh37) |
| `liftover/hg19ToHg38.over.chain` | UCSC liftover chain from GRCh37 to GRCh38 |
| `MAGMA/NCBI37.3.gene.loc` | MAGMA GRCh37 Entrez gene coordinates |
| `MSigDB_v2026.1/*.entrez.gmt` | MSigDB v2026.1 GMT files (`c2.cp`, `c5.go`, `c8.all`) |
| `GWAS_public/metadata.csv` | Manifest of public European GWAS summary statistics (`Trait_ID`, `Trait_Category`, `Trait_Name`, `Build`, `Filename`, `Trait_Type`, `N_Total`, `N_Cases`, `N_Controls`) |
| `eQTL/{GTEx,Brotman2025,Broadaway2024,Susztak}/` | Tissue eQTL summary statistics in GRCh38 (GTEx v8) or GRCh37 (Brotman, Broadaway, Susztak) |
| `eQTL/GTEx_v8/*.v8.{signif_variant_gene_pairs,egenes}.txt.gz` | GTEx v8 significant cis-eQTL pairs (`variant_id`, `gene_id`, `pval_nominal`) and eGene tables (`gene_id`, `gene_name`, `minor_allele_count`, `maf`) across 13 tissues for `07_eQTL_enrichment/` |
| `eQTL/{Broadaway2024,Brotman2025,Susztak}/` | External cis-eQTL files for `07_eQTL_enrichment/`: Broadaway liver (`Liver_eQTL_Meta_Marginal_20240530.tar.gz` or extracted `Liver_eQTL/`), Brotman adipose (`marginal_byChr_AllAncestry.tar.gz` or extracted `Adipose_tissue_marginal_byChr_AllAncestry/`), and Susztak kidney ASE (`ASE_RASQUAL_613_Tubule_Significant_Associations.txt.gz`, `ASE_RASQUAL_522_Glomeruli_Significant_Associations.txt.gz`) |
