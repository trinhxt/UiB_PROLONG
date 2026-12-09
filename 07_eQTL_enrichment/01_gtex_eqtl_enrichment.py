#!/usr/bin/env python3
"""13-tissue GTEx v8 cis-eQTL hypergeometric enrichment of PROLONG cis-pQTLs (GRCh38).

Computes one-sided upper-tail hypergeometric enrichment in log space (scipy.stats.hypergeom.logsf)
between PROLONG cis-pQTL variants and GTEx v8 significant variant-gene pairs across 13 tissues,
estimates per-tissue GTEx donor counts from egenes files (median MAC / (2 * MAF)), calculates
95% Poisson confidence intervals on fold-enrichment, exports annotated per-tissue shared variant
tables, caches GTEx GRCh38 variant key sets, and identifies the strongest GTEx eQTL tissue per
pQTL variant.
"""

import argparse
import gzip
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, hypergeom


GTEX_TISSUES = [
    ("Kidney_Cortex",         "Kidney (cortex)",       "Kidney"),
    ("Liver",                 "Liver",                 "Liver"),
    ("Adipose_Subcutaneous",  "Adipose (subcut.)",     "Adipose"),
    ("Pancreas",              "Pancreas",              "Pancreas"),
    ("Adrenal_Gland",         "Adrenal gland",         "Endocrine"),
    ("Artery_Coronary",       "Artery (coronary)",     "Cardiovascular"),
    ("Artery_Aorta",          "Artery (aorta)",        "Cardiovascular"),
    ("Artery_Tibial",         "Artery (tibial)",       "Cardiovascular"),
    ("Brain_Hypothalamus",    "Brain (hypothalamus)",  "CNS"),
    ("Breast_Mammary_Tissue", "Breast (mammary)",      "Other"),
    ("Muscle_Skeletal",       "Muscle (skeletal)",     "Musculoskeletal"),
    ("Nerve_Tibial",          "Nerve (tibial)",        "Nervous"),
    ("Whole_Blood",           "Whole blood",           "Blood_Immune"),
]


def norm_keys(variant_ids: pd.Series) -> pd.Series:
    """Normalize chr_pos_ref_alt[_b38] IDs to orientation-agnostic 'chr:pos:a1_a2' keys."""
    parts = variant_ids.astype(str).str.split("_", expand=True)
    chrom = parts[0].str.replace("^chr", "", regex=True)
    pos, a, b = parts[1], parts[2], parts[3]
    lo = np.where(a <= b, a, b)
    hi = np.where(a <= b, b, a)
    return pd.Series(chrom + ":" + pos + ":" + lo + "_" + hi, index=variant_ids.index)


def join_unique(series: pd.Series) -> str:
    return ";".join(sorted({str(x) for x in series if pd.notna(x) and str(x) != ""}))


def read_table(path: Path, usecols=None) -> pd.DataFrame:
    suffix = path.suffix.lower()
    if suffix in {".xlsx", ".xls"}:
        return pd.read_excel(path, dtype=str, usecols=usecols)
    sep = "\t" if suffix in {".tsv", ".txt"} else ","
    return pd.read_csv(path, sep=sep, dtype=str, usecols=usecols)


def save_gz_keys(path: Path, keys: set) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write("\n".join(sorted(keys)))


def estimate_gtex_donors(egenes_path: Path) -> int:
    eg = pd.read_csv(egenes_path, sep="\t", usecols=["minor_allele_count", "maf"], compression="gzip")
    eg = eg[pd.to_numeric(eg["maf"], errors="coerce") > 0]
    if eg.empty:
        return 0
    return int(round(float(np.nanmedian(eg["minor_allele_count"] / (2.0 * eg["maf"])))))


def resolve_default_gtex_dir() -> Path:
    env_gtex = os.environ.get("GTEX_EQTL_DIR", "")
    if env_gtex:
        return Path(env_gtex)
    ref_root = Path(os.environ.get("PROLONG_REF_DIR", "ref"))
    eqtl_root = Path(os.environ.get("EQTL_PUBLIC_DIR", str(ref_root / "eQTL")))
    cand_v8 = eqtl_root / "GTEx_v8"
    return cand_v8 if cand_v8.is_dir() else eqtl_root / "GTEx"


def parse_args() -> argparse.Namespace:
    out_root = Path(os.environ.get("PROLONG_OUT_DIR", "output"))
    pqtl_out = Path(os.environ.get("PQTL_OUT_DIR", str(out_root / "03_pQTL")))
    default_out = Path(os.environ.get("EQTL_ENRICH_OUT_DIR", str(out_root / "07_eQTL_enrichment")))

    parser = argparse.ArgumentParser(
        description="GTEx v8 13-tissue cis-eQTL enrichment for PROLONG cis-pQTL variants (GRCh38)."
    )
    parser.add_argument(
        "--pqtl-file",
        type=Path,
        default=pqtl_out / "PROLONG_significant_pQTLs_GRCh38_genenames.xlsx",
        help="GRCh38 PROLONG cis-pQTL table (.xlsx, .csv, or .tsv).",
    )
    parser.add_argument(
        "--gtex-dir",
        type=Path,
        default=resolve_default_gtex_dir(),
        help="Directory containing GTEx v8 *.v8.signif_variant_gene_pairs.txt.gz and *.v8.egenes.txt.gz.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=default_out,
        help="Output directory for enrichment summaries, caches, and shared variant tables.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.pqtl_file.exists():
        raise FileNotFoundError(f"Missing pQTL file: {args.pqtl_file}")
    if not args.gtex_dir.is_dir():
        raise FileNotFoundError(f"Missing GTEx v8 directory: {args.gtex_dir}")

    out_dir = args.out_dir
    shared_dir = out_dir / "shared_variants"
    gtex_cache_dir = out_dir / "gtex_keys_cache"
    shared_dir.mkdir(parents=True, exist_ok=True)
    gtex_cache_dir.mkdir(parents=True, exist_ok=True)

    pq = read_table(
        args.pqtl_file,
        usecols=[
            "variantId_hg38", "rsid", "CHR_hg38", "BP_hg38",
            "REF", "ALT", "gene_symbol", "UniProt_Gene", "P",
        ],
    )
    pq = pq[pq["variantId_hg38"].notna()].copy()
    pq["key"] = norm_keys(pq["variantId_hg38"])
    pq["P"] = pd.to_numeric(pq["P"], errors="coerce")

    annot = (
        pq.groupby("key")
        .agg(
            rsid=("rsid", "first"),
            chr_hg38=("CHR_hg38", "first"),
            pos_hg38=("BP_hg38", "first"),
            ref=("REF", "first"),
            alt=("ALT", "first"),
            pqtl_genes=("gene_symbol", join_unique),
            pqtl_proteins=("UniProt_Gene", join_unique),
            pqtl_min_P=("P", "min"),
            n_pqtl_assoc=("P", "size"),
        )
        .reset_index()
    )
    pqtl_keys = set(annot["key"])
    n_pqtl = len(pqtl_keys)
    (out_dir / "pqtl_variant_keys.txt").write_text("\n".join(sorted(pqtl_keys)), encoding="utf-8")
    print(f"Unique PROLONG pQTL variants (GRCh38): {n_pqtl:,}")

    tissue_sets = {}
    donor_counts = {}
    universe = set(pqtl_keys)
    pmat = pd.DataFrame(index=sorted(pqtl_keys))

    for stem, disp, cat in GTEX_TISSUES:
        pairs_path = args.gtex_dir / f"{stem}.v8.signif_variant_gene_pairs.txt.gz"
        egenes_path = args.gtex_dir / f"{stem}.v8.egenes.txt.gz"
        if not pairs_path.exists():
            continue

        df = pd.read_csv(
            pairs_path,
            sep="\t",
            usecols=["variant_id", "gene_id", "pval_nominal"],
            compression="gzip",
        )
        df["key"] = norm_keys(df["variant_id"])
        keys = set(df["key"].unique())
        tissue_sets[(stem, disp, cat)] = keys
        universe |= keys
        save_gz_keys(gtex_cache_dir / f"{stem}.txt.gz", keys)

        id2name = {}
        if egenes_path.exists():
            donor_counts[stem] = estimate_gtex_donors(egenes_path)
            eg = pd.read_csv(egenes_path, sep="\t", usecols=["gene_id", "gene_name"], compression="gzip")
            id2name = dict(zip(eg["gene_id"], eg["gene_name"]))
        else:
            donor_counts[stem] = 0

        sh = df.loc[df["key"].isin(pqtl_keys), ["key", "gene_id", "pval_nominal"]].copy()
        if not sh.empty:
            pmat[disp] = sh.groupby("key")["pval_nominal"].min()
            sh["egene"] = sh["gene_id"].map(id2name).fillna(sh["gene_id"])
            agg = (
                sh.groupby("key")
                .agg(gtex_egenes=("egene", join_unique), n_gtex_egenes=("egene", "nunique"))
                .reset_index()
            )
            shared_out = annot[annot["key"].isin(agg["key"])].merge(agg, on="key", how="left")
            shared_out.insert(1, "tissue", disp)
            shared_out = shared_out.sort_values("pqtl_min_P")
            shared_out.to_csv(shared_dir / f"{stem}_shared_variants.csv", index=False)
        else:
            pmat[disp] = np.nan

        print(f"  {stem}: {len(keys):,} eQTL variants, {sh['key'].nunique():,} shared, n={donor_counts[stem]}")

    if not tissue_sets:
        raise RuntimeError(f"No GTEx v8 *.v8.signif_variant_gene_pairs.txt.gz files found in {args.gtex_dir}")

    # Per-variant strongest GTEx eQTL tissue (minimum nominal P across tissues)
    has_eqtl = pmat.notna().any(axis=1)
    best_tissue = pd.Series("none", index=pmat.index, dtype=object)
    if has_eqtl.any():
        best_tissue.loc[has_eqtl] = pmat.loc[has_eqtl].idxmin(axis=1)
    best_df = pd.DataFrame({
        "key": pmat.index,
        "best_eqtl_tissue": best_tissue.to_numpy(),
        "best_eqtl_pval": pmat.min(axis=1).to_numpy(),
        "n_eqtl_tissues": pmat.notna().sum(axis=1).to_numpy(),
    })
    best_df.to_csv(out_dir / "pqtl_best_eqtl_tissue.csv", index=False)

    n_universe = len(universe)
    rows = []
    for (stem, disp, cat), t_keys in tissue_sets.items():
        a = len(pqtl_keys & t_keys)
        b = n_pqtl - a
        c = len(t_keys) - a
        d = n_universe - a - b - c
        logp = float(hypergeom.logsf(a - 1, n_universe, len(t_keys), n_pqtl)) if a > 0 else 0.0
        neglog10_p = -logp / np.log(10.0) if a > 0 else 0.0
        p_value = float(np.exp(logp))
        odds_ratio = (a * d) / (b * c) if (b * c) > 0 else np.inf
        expected = len(t_keys) / n_universe * n_pqtl
        fold = a / expected if expected > 0 else np.inf
        ci_lo = float(chi2.ppf(0.025, 2 * a) / 2.0) / expected if (a > 0 and expected > 0) else 0.0
        ci_hi = float(chi2.ppf(0.975, 2 * a + 2) / 2.0) / expected if expected > 0 else np.inf

        rows.append({
            "tissue_file": stem,
            "tissue": disp,
            "category": cat,
            "n_eqtl_variants": len(t_keys),
            "n_pqtl_overlap": a,
            "pct_pqtl_overlap": 100.0 * a / n_pqtl,
            "expected_overlap": expected,
            "fold_enrichment": fold,
            "odds_ratio": odds_ratio,
            "p_value": p_value,
            "neglog10_p": neglog10_p,
            "n_gtex_samples": donor_counts[stem],
            "fold_ci_lo": ci_lo,
            "fold_ci_hi": ci_hi,
        })

    res = pd.DataFrame(rows)
    n_tissues = len(res)
    neglog10_bonf = float(-np.log10(0.05 / n_tissues))
    res["significant_bonf"] = res["neglog10_p"] > neglog10_bonf
    res = res.sort_values("neglog10_p", ascending=False).reset_index(drop=True)

    core_cols = [
        "tissue_file", "tissue", "category", "n_eqtl_variants", "n_pqtl_overlap",
        "pct_pqtl_overlap", "expected_overlap", "fold_enrichment", "odds_ratio",
        "p_value", "neglog10_p", "significant_bonf",
    ]
    res[core_cols].to_csv(out_dir / "eqtl_enrichment_results.csv", index=False)
    res.to_csv(out_dir / "fold_enrichment_with_samplesize.csv", index=False)

    pd.DataFrame([{
        "n_pqtl_variants": n_pqtl,
        "universe_size": n_universe,
        "n_tissues": n_tissues,
        "bonferroni_threshold_p": 0.05 / n_tissues,
        "neglog10_bonferroni": neglog10_bonf,
    }]).to_csv(out_dir / "eqtl_enrichment_meta.csv", index=False)

    print(f"GTEx universe |U| = {n_universe:,} across {n_tissues} tissues; outputs written to {out_dir}")


if __name__ == "__main__":
    main()
