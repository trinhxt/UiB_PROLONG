#!/usr/bin/env bash
# ==============================================================================
# 04_pathway_magma/01_magma_gene_analysis.sh
#
# Manuscript Section:
#   Protein Quantitative Trait Loci analysis — Gene-set enrichment analysis of pQTLs
#
# Purpose:
#   Annotate SNPs to NCBI37.3 gene boundaries (5 kb upstream, 1.5 kb downstream)
#   and run MAGMA (v1.10) gene-level association analysis per protein using the
#   1000 Genomes European reference panel.
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../config/config.sh
source "$SCRIPT_DIR/../config/config.sh"

ASSOC_DIR="$PQTL_OUT_DIR/association"
GENE_OUT_DIR="$MAGMA_OUT_DIR/gene_level"
ANNOT_PREFIX="$MAGMA_OUT_DIR/g1000_eur_annotated"
SYNONYM_FILE="$MAGMA_OUT_DIR/custom_plink.synonyms"

mkdir -p "$GENE_OUT_DIR"

# 1. SNP-to-gene annotation
if [[ ! -f "${ANNOT_PREFIX}.genes.annot" ]]; then
  awk '{print $2, $1, $4}' "${REF_1000G_EUR}.bim" > "$MAGMA_OUT_DIR/g1000_eur.snp.loc"
  "$MAGMA_BIN" \
    --annotate window=5,1.5 \
    --snp-loc "$MAGMA_OUT_DIR/g1000_eur.snp.loc" \
    --gene-loc "$MAGMA_GENE_LOC" \
    --out "$ANNOT_PREFIX"
fi

# 2. Identify unique proteins and build coordinate-to-rsID synonym dictionary
if [[ ! -f "$GENE_OUT_DIR/protein_list.txt" ]]; then
  find "$ASSOC_DIR" -maxdepth 1 -name "PROLONG_Abundance_chr*.glm.linear" \
    | sed -E 's/.*\.([A-Za-z0-9_-]+)\.glm\.linear/\1/' \
    | sort -u > "$GENE_OUT_DIR/protein_list.txt"
fi

if [[ ! -f "$SYNONYM_FILE" ]]; then
  template_prot="$(head -n 1 "$GENE_OUT_DIR/protein_list.txt")"
  awk 'FNR!=1 {print $1, $2, $3}' "$ASSOC_DIR"/PROLONG_Abundance_chr*."${template_prot}".glm.linear \
    > "$MAGMA_OUT_DIR/plink_template.tmp"
  awk '
    NR==FNR { map[$1 ":" $4] = $2; next }
    {
      chr = $1; sub(/^chr/, "", chr);
      key = chr ":" $2;
      if (key in map) print map[key], $3
    }
  ' "${REF_1000G_EUR}.bim" "$MAGMA_OUT_DIR/plink_template.tmp" > "$SYNONYM_FILE"
  rm -f "$MAGMA_OUT_DIR/plink_template.tmp"
fi

# 3. Parallel MAGMA gene-level execution
worker="$GENE_OUT_DIR/magma_gene_worker.sh"
cat << 'EOF' > "$worker"
#!/usr/bin/env bash
set -euo pipefail
PROT="$1"
ASSOC_DIR="$2"
GENE_OUT_DIR="$3"
MAGMA_BIN="$4"
REF_BFILE="$5"
ANNOT_PREFIX="$6"
SYNONYM_FILE="$7"

if [[ -f "$GENE_OUT_DIR/${PROT}.genes.raw" ]]; then
  exit 0
fi

PVAL_TMP="$GENE_OUT_DIR/${PROT}.pval.tmp"
awk '
  FNR==1 && NR==1 { sub(/^#/, ""); print; next }
  FNR!=1 { print }
' "$ASSOC_DIR"/PROLONG_Abundance_chr*.${PROT}.glm.linear > "$PVAL_TMP"

"$MAGMA_BIN" \
  --bfile "$REF_BFILE" \
  synonyms="$SYNONYM_FILE" synonym-dup=drop \
  --pval "$PVAL_TMP" use=ID,P ncol=OBS_CT \
  --gene-annot "${ANNOT_PREFIX}.genes.annot" \
  --out "$GENE_OUT_DIR/${PROT}" > /dev/null 2>&1 || true

rm -f "$PVAL_TMP"
EOF
chmod +x "$worker"

xargs -P "$THREADS" -I {} "$worker" "{}" \
  "$ASSOC_DIR" "$GENE_OUT_DIR" "$MAGMA_BIN" "$REF_1000G_EUR" "$ANNOT_PREFIX" "$SYNONYM_FILE" \
  < "$GENE_OUT_DIR/protein_list.txt"

rm -f "$worker"
echo "Completed MAGMA gene-level analysis in: $GENE_OUT_DIR"
