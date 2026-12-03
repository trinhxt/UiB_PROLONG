#!/usr/bin/env python3
"""
04_pathway_magma/03_compute_per_protein_fdr.py

Manuscript Section:
  Protein Quantitative Trait Loci analysis — Gene-set enrichment analysis of pQTLs

Purpose:
  Parse raw MAGMA competitive `.gsa.out` files across MSigDB collections
  (GSA_c2.cp, GSA_c5.go, GSA_c8.all) and apply Benjamini-Hochberg False
  Discovery Rate (FDR) correction separately for each protein across all
  tested pathways within each database, retaining pathways with FDR < 0.05.
"""

import argparse
import glob
import os
import numpy as np
import pandas as pd


DATABASES = ["GSA_c2.cp", "GSA_c5.go", "GSA_c8.all"]


def compute_bh_fdr(p_values: np.ndarray) -> np.ndarray:
    """Monotonic Benjamini-Hochberg adjusted P-values for an ascending-sorted array."""
    n_tests = len(p_values)
    ranks = np.arange(1, n_tests + 1, dtype=float)
    fdr = p_values * n_tests / ranks
    fdr = np.minimum.accumulate(fdr[::-1])[::-1]
    return np.clip(fdr, a_min=0.0, a_max=1.0)


def parse_gsa_file(file_path: str, db_name: str) -> pd.DataFrame:
    protein_id = os.path.basename(file_path).replace(".gsa.out", "")
    rows = []
    with open(file_path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("VARIABLE"):
                continue
            parts = line.split()
            if len(parts) >= 8:
                try:
                    rows.append([
                        protein_id,
                        db_name,
                        parts[7],          # FULL_NAME / VARIABLE
                        int(parts[2]),     # NGENES
                        float(parts[3]),   # BETA
                        float(parts[4]),   # BETA_STD
                        float(parts[5]),   # SE
                        float(parts[6]),   # P
                    ])
                except ValueError:
                    continue
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(
        rows,
        columns=["PROTEIN", "DATABASE", "VARIABLE", "NGENES", "BETA", "BETA_STD", "SE", "P"],
    )
    df = df.sort_values("P", kind="mergesort").reset_index(drop=True)
    df["FDR"] = compute_bh_fdr(df["P"].to_numpy(dtype=float))
    return df[df["FDR"] < 0.05]


def main() -> None:
    parser = argparse.ArgumentParser(description="Per-protein BH FDR calculation for MAGMA GSA.")
    default_root = os.environ.get("MAGMA_OUT_DIR", os.path.join("output", "04_pathway_magma"))
    parser.add_argument("--gsa-dir", default=os.path.join(default_root, "GSA"))
    parser.add_argument("--output", default=os.path.join(default_root, "GSA_all_pQTLs_FDR.tsv"))
    args = parser.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    if os.path.exists(args.output):
        os.remove(args.output)

    write_header = True
    total_sig = 0

    for db in DATABASES:
        db_dir = os.path.join(args.gsa_dir, db)
        if not os.path.isdir(db_dir):
            continue
        sig_frames = []
        for gsa_path in sorted(glob.glob(os.path.join(db_dir, "*.gsa.out"))):
            sig_df = parse_gsa_file(gsa_path, db)
            if not sig_df.empty:
                sig_frames.append(sig_df)
        if sig_frames:
            combined = pd.concat(sig_frames, ignore_index=True)
            total_sig += len(combined)
            combined.to_csv(
                args.output,
                sep="\t",
                index=False,
                mode="a",
                header=write_header,
            )
            write_header = False

    print(f"Total per-protein FDR < 0.05 pathway associations retained: {total_sig}")


if __name__ == "__main__":
    main()
