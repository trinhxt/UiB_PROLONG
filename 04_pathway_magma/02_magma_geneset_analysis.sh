#!/usr/bin/env bash
# ==============================================================================
# 04_pathway_magma/02_magma_geneset_analysis.sh
#
# Manuscript Section:
#   Protein Quantitative Trait Loci analysis — Gene-set enrichment analysis of pQTLs
#
# Purpose:
#   Run competitive MAGMA (v1.10) gene-set enrichment analysis for each protein
#   against MSigDB (v2026.1) canonical pathways (C2.CP), Gene Ontology (C5.GO),
#   and cell-type signature (C8) collections.
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../config/config.sh
source "$SCRIPT_DIR/../config/config.sh"

GENE_OUT_DIR="$MAGMA_OUT_DIR/gene_level"
GSA_BASE_DIR="$MAGMA_OUT_DIR/GSA"
mkdir -p "$GSA_BASE_DIR"

GENE_SET_FILES=(
  "$MSIGDB_DIR/c2.cp.v2026.1.Hs.entrez.gmt"
  "$MSIGDB_DIR/c5.go.v2026.1.Hs.entrez.gmt"
  "$MSIGDB_DIR/c8.all.v2026.1.Hs.entrez.gmt"
)

for set_file in "${GENE_SET_FILES[@]}"; do
  if [[ ! -f "$set_file" ]]; then
    echo "Warning: MSigDB GMT file not found: $set_file. Skipping." >&2
    continue
  fi

  db_prefix="$(basename "$set_file" | cut -d'.' -f1,2)"
  gsa_out_dir="$GSA_BASE_DIR/GSA_${db_prefix}"
  mkdir -p "$gsa_out_dir"

  worker="$GSA_BASE_DIR/worker_gsa_${db_prefix}.sh"
  cat << 'EOF' > "$worker"
#!/usr/bin/env bash
set -euo pipefail
PROT="$1"
RAW_FILE="$2/${PROT}.genes.raw"
GSA_DIR="$3"
MAGMA_BIN="$4"
SET_FILE="$5"

[[ ! -f "$RAW_FILE" ]] && exit 0
[[ -f "$GSA_DIR/${PROT}.gsa.out" ]] && exit 0

"$MAGMA_BIN" \
  --gene-results "$RAW_FILE" \
  --set-annot "$SET_FILE" \
  --out "$GSA_DIR/${PROT}" > /dev/null 2>&1 || true
EOF
  chmod +x "$worker"

  xargs -P "$THREADS" -I {} "$worker" "{}" \
    "$GENE_OUT_DIR" "$gsa_out_dir" "$MAGMA_BIN" "$set_file" \
    < "$GENE_OUT_DIR/protein_list.txt"

  rm -f "$worker"
done

"$PYTHON_BIN" "$SCRIPT_DIR/03_compute_per_protein_fdr.py" \
  --gsa-dir "$GSA_BASE_DIR" \
  --output "$MAGMA_OUT_DIR/GSA_all_pQTLs_FDR.tsv"

echo "Completed MAGMA competitive gene-set enrichment and per-protein FDR adjustment."
