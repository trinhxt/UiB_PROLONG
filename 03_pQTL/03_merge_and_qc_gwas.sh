#!/usr/bin/env bash
# ==============================================================================
# 03_pQTL/03_merge_and_qc_gwas.sh
#
# Manuscript Section:
#   Protein Quantitative Trait Loci analysis — Genome-Wide Association Analysis
#
# Purpose:
#   1. Compute per-protein genomic inflation factors (lambda_GC) across all
#      additive autosomal test statistics for GWAS quality control.
#   2. Merge chromosome-level summary statistics retaining common additive SNPs
#      (0.05 < A1_FREQ < 0.95) passing P < 1e-5 for downstream cis/trans mapping.
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../config/config.sh
source "$SCRIPT_DIR/../config/config.sh"

OUT_ASSOC="$PQTL_OUT_DIR/association"
QC_DIR="$PQTL_OUT_DIR/qc"
OUT_MERGED="$PQTL_OUT_DIR/PROLONG_Abundance_filtered.txt"

mkdir -p "$QC_DIR"

shopt -s nullglob
assoc_files=( "$OUT_ASSOC"/PROLONG_Abundance_chr*.glm.linear )
shopt -u nullglob

if [[ ${#assoc_files[@]} -eq 0 ]]; then
  echo "ERROR: No .glm.linear files found in $OUT_ASSOC" >&2
  exit 1
fi

# ==============================================================================
# 1. PER-PROTEIN GENOMIC INFLATION (LAMBDA_GC) QC
# ==============================================================================
find "$OUT_ASSOC" -maxdepth 1 -name "PROLONG_Abundance_chr*.glm.linear" \
  | awk -F'/' '{print $NF}' \
  | sed -E 's/\.glm\.linear$//; s/^PROLONG_Abundance_chr[0-9]+\.//' \
  | sort -u > "$QC_DIR/protein_list.tmp"

echo "PROTEIN_ID,Lambda_GC,N_Variants" > "$QC_DIR/lambda_gc_summary.csv"

while IFS= read -r prot; do
  tmp_p="$QC_DIR/${prot}.p.tmp"
  awk 'FNR>1 && $10=="ADD" && $15!="NA" && $15!="" {print $15}' \
    "$OUT_ASSOC"/PROLONG_Abundance_chr*."${prot}".glm.linear | LC_ALL=C sort -n > "$tmp_p"
  tot=$(wc -l < "$tmp_p")
  if [[ "$tot" -gt 0 ]]; then
    mid=$(( (tot + 1) / 2 ))
    lam=$(awk -v mid="$mid" -v tot="$tot" '
      function qnorm(p) {
        a1=-39.69683028665376; a2=220.9460984245205; a3=-275.9285104469687;
        a4=138.3577518672690;  a5=-30.66479806614716; a6=2.506628277459239;
        b1=-54.47609879822406; b2=161.5858368580409;  b3=-155.6989798598866;
        b4=66.80131188771972;  b5=-13.28068155288572;
        c1=-0.007784894002430293; c2=-0.3223964580411365; c3=-2.400758277161838;
        c4=-2.549732539343734;    c5=4.374664141464968;   c6=2.938163982698783;
        d1=0.007784695709041462;  d2=0.3224671290700398;  d3=2.445134137142996;
        d4=3.754408661907416;
        if (p < 0.02425) {
          q = sqrt(-2*log(p));
          return (((((c1*q+c2)*q+c3)*q+c4)*q+c5)*q+c6)/((((d1*q+d2)*q+d3)*q+d4)*q+1);
        } else if (p <= 0.97575) {
          q = p - 0.5; r = q*q;
          return (((((a1*r+a2)*r+a3)*r+a4)*r+a5)*r+a6)*q/(((((b1*r+b2)*r+b3)*r+b4)*r+b5)*r+1);
        } else {
          q = sqrt(-2*log(1-p));
          return -(((((c1*q+c2)*q+c3)*q+c4)*q+c5)*q+c6)/((((d1*q+d2)*q+d3)*q+d4)*q+1);
        }
      }
      NR==mid { if (tot%2==1) p_med=$1; else v1=$1 }
      NR==mid+1 && tot%2==0 { p_med=(v1+$1)/2 }
      END {
        if (p_med=="" || p_med<=0 || p_med>=1) print "NA";
        else { z=qnorm(1.0 - p_med/2.0); printf "%.4f\n", (z*z)/0.4549364 }
      }
    ' "$tmp_p")
    echo "${prot},${lam},${tot}" >> "$QC_DIR/lambda_gc_summary.csv"
  fi
  rm -f "$tmp_p"
done < "$QC_DIR/protein_list.tmp"
rm -f "$QC_DIR/protein_list.tmp"

# ==============================================================================
# 2. MERGE & FILTER ADDITIVE SUMMARY STATISTICS (P < 1e-5, MAF > 0.05)
# ==============================================================================
rm -f "$OUT_MERGED" "${OUT_MERGED}.gz"
head -n 1 "${assoc_files[0]}" | awk '{for(i=1;i<=15;i++) printf("%s\t",$i); print "PROTEIN_ID"}' > "$OUT_MERGED"

find "$OUT_ASSOC" -maxdepth 1 -name "PROLONG_Abundance_chr*.glm.linear" | sort > "$QC_DIR/all_files.list"
total_lines=$(wc -l < "$QC_DIR/all_files.list")
n_workers="${THREADS:-4}"
lines_per_chunk=$(( (total_lines + n_workers - 1) / n_workers ))

split -l "$lines_per_chunk" -d "$QC_DIR/all_files.list" "$QC_DIR/worker_chunk_"

for chunk in "$QC_DIR"/worker_chunk_*; do
  (
    while IFS= read -r f; do
      base="$(basename "$f")"
      prot_id="$(echo "$base" | sed -E 's/\.glm\.linear$//; s/^PROLONG_Abundance_chr[0-9]+\.//')"
      awk -v pid="$prot_id" '
        NR>1 && $10=="ADD" && $15!="NA" && ($15 + 0) < 0.00001 && ($9 > 0.05 && $9 < 0.95) {
          for (i=1; i<=15; i++) printf("%s\t", $i);
          print pid
        }
      ' "$f"
    done < "$chunk" > "${chunk}.out"
  ) &
done
wait

cat "$QC_DIR"/worker_chunk_*.out >> "$OUT_MERGED"
rm -f "$QC_DIR/all_files.list" "$QC_DIR"/worker_chunk_*
gzip -f "$OUT_MERGED"

echo "Saved merged candidate pQTL summary statistics to: ${OUT_MERGED}.gz"
