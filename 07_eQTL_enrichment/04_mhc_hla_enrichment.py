#!/usr/bin/env python3
"""Extended MHC/HLA pQTL-eQTL overlap and MR-causal HLA eGene summary (Figure S4a/b).

Summarizes PROLONG cis-pQTL and GTEx v8 cis-eQTL overlaps within the extended MHC window
(chr6:28,500,000-33,500,000, GRCh38) across all 13 tissues, intersects them with
FDR-significant HLA Mendelian randomization instruments when available, and exports matched
regional-background versus MR-causal HLA eGene matrices (including the 'non-HLA (MHC)'
aggregate row) and HLA protein-by-endpoint counts.
"""

import argparse
import os
from pathlib import Path

import pandas as pd


MHC_CHR = "6"
MHC_LO = 28_500_000
MHC_HI = 33_500_000
NONHLA_ROW = "non-HLA (MHC)"

CAT_ORDER = [
    "Kidney", "Liver", "Adipose", "Pancreas", "Cardiovascular", "CNS",
    "Nervous", "Blood_Immune", "Musculoskeletal", "Endocrine", "Other",
]


def read_mr_table(path: Path, sheet_name: str) -> pd.DataFrame:
    suffix = path.suffix.lower()
    if suffix in {".xlsx", ".xls"}:
        return pd.read_excel(path, sheet_name=sheet_name)
    sep = "\t" if suffix in {".tsv", ".txt"} else ","
    return pd.read_csv(path, sep=sep)


def parse_args() -> argparse.Namespace:
    out_root = Path(os.environ.get("PROLONG_OUT_DIR", "output"))
    mr_out = Path(os.environ.get("MR_OUT_DIR", str(out_root / "05_mendelian_randomization")))
    default_out = Path(os.environ.get("EQTL_ENRICH_OUT_DIR", str(out_root / "07_eQTL_enrichment")))

    parser = argparse.ArgumentParser(
        description="Extended MHC/HLA pQTL-eQTL overlap and MR-causal HLA eGene summaries."
    )
    parser.add_argument("--out-dir", type=Path, default=default_out)
    parser.add_argument(
        "--mr-file",
        type=Path,
        default=mr_out / "GWAS_MR" / "PROLONG_MR_results.xlsx",
        help="MR summary workbook/CSV containing HLA region hits and instrument rsIDs.",
    )
    parser.add_argument("--mr-sheet", default="Significant Hits")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    out_dir = args.out_dir
    shared_dir = out_dir / "shared_variants"
    enr_path = out_dir / "eqtl_enrichment_results.csv"

    if not enr_path.exists():
        raise FileNotFoundError(f"Missing {enr_path}; run 01_gtex_eqtl_enrichment.py first.")

    res = pd.read_csv(enr_path)
    res["cat_rank"] = res["category"].map({c: i for i, c in enumerate(CAT_ORDER)})
    res = res.sort_values(["cat_rank", "tissue"]).reset_index(drop=True)

    donor_map = {}
    ss_path = out_dir / "fold_enrichment_with_samplesize.csv"
    if ss_path.exists():
        donor_map = pd.read_csv(ss_path).set_index("tissue")["n_gtex_samples"].to_dict()

    # 1. Regional background MHC/HLA summary across GTEx tissues
    bg_per_tissue = []
    bg_hla_long = []
    tissue_mhc_frames = {}

    for row in res.itertuples():
        fpath = shared_dir / f"{row.tissue_file}_shared_variants.csv"
        if not fpath.exists():
            continue
        df = pd.read_csv(fpath)
        df["pos_hg38"] = pd.to_numeric(df["pos_hg38"], errors="coerce")
        mhc = df[
            (df["chr_hg38"].astype(str).str.replace("^chr", "", regex=True) == MHC_CHR)
            & (df["pos_hg38"].between(MHC_LO, MHC_HI))
        ].copy()
        tissue_mhc_frames[row.tissue_file] = mhc
        if mhc.empty:
            continue

        eg = mhc.assign(egene=mhc["gtex_egenes"].fillna("").str.split(";")).explode("egene")
        eg["egene"] = eg["egene"].str.strip()
        eg = eg[eg["egene"] != ""]
        hla = eg[eg["egene"].str.startswith("HLA-")]

        for gene, n_var in hla.groupby("egene")["key"].nunique().items():
            bg_hla_long.append({
                "tissue": row.tissue,
                "category": row.category,
                "HLA_egene": gene,
                "n_shared_variants": int(n_var),
            })

        pqtl_prot = sorted({p for s in mhc["pqtl_proteins"].dropna() for p in str(s).split(";") if p})
        bg_per_tissue.append({
            "tissue": row.tissue,
            "category": row.category,
            "n_gtex_donors": donor_map.get(row.tissue),
            "n_shared_mhc_variants": int(mhc["key"].nunique()),
            "n_distinct_eGenes": int(eg["egene"].nunique()),
            "n_HLA_eGenes": int(hla["egene"].nunique()),
            "HLA_eGenes": ";".join(sorted(hla["egene"].unique())),
            "n_pQTL_proteins": len(pqtl_prot),
            "pQTL_proteins": ";".join(pqtl_prot[:40]),
            "min_pQTL_P": mhc["pqtl_min_P"].min(),
        })

    pd.DataFrame(bg_per_tissue).to_csv(out_dir / "mhc_summary_per_tissue.csv", index=False)
    pd.DataFrame(bg_hla_long).to_csv(out_dir / "mhc_HLA_egene_by_tissue.csv", index=False)
    print(f"Wrote background MHC summaries for {len(bg_per_tissue)} tissues.")

    # 2. MR-causal HLA intersection and matched background vs MR matrices
    if not args.mr_file.exists():
        print(f"MR results file not found ({args.mr_file}); skipping MR-HLA intersection tables.")
        return

    mr = read_mr_table(args.mr_file, sheet_name=args.mr_sheet)
    hla_mr = mr[mr["HLA Region"] == "HLA"].copy()
    if hla_mr.empty:
        print("No HLA rows found in MR results; skipping MR-HLA tables.")
        return

    inst = hla_mr.assign(rsid=hla_mr["Instrument rsIDs"].fillna("").str.split(";")).explode("rsid")
    inst["rsid"] = inst["rsid"].str.strip()
    inst = inst[inst["rsid"] != ""]

    inst_summary = (
        inst.groupby("rsid")
        .agg(
            n_MR_hits=("Trait Name", "size"),
            pQTL_proteins=("Gene Symbol", lambda s: ";".join(sorted(set(s.dropna().astype(str))))),
            trait_categories=("Trait Category", lambda s: ";".join(sorted(set(s.dropna().astype(str))))),
            traits=("Trait Name", lambda s: ";".join(sorted(set(s.dropna().astype(str))))),
            min_MR_P=("Primary P-value", "min"),
            lead_bp_hg38=("Lead BP (GRCh38)", "min"),
        )
        .reset_index()
        .sort_values("min_MR_P")
    )
    inst_summary.to_csv(out_dir / "mr_hla_instruments.csv", index=False)
    mr_rsids = set(inst_summary["rsid"])

    pm = hla_mr.groupby(["Gene Symbol", "Trait Name"]).size().rename("n").reset_index()
    cat_of = hla_mr.drop_duplicates("Trait Name").set_index("Trait Name")["Trait Category"].to_dict()
    pm.assign(trait_category=pm["Trait Name"].map(cat_of)).to_csv(
        out_dir / "mr_hla_protein_by_trait.csv", index=False
    )

    mr_egene_rows = []
    matched_rows = []
    for row in res.itertuples():
        base = tissue_mhc_frames.get(row.tissue_file)
        if base is None:
            continue
        mr_sub = base[base["rsid"].isin(mr_rsids)]

        if not mr_sub.empty:
            eg_mr = mr_sub.assign(egene=mr_sub["gtex_egenes"].fillna("").str.split(";")).explode("egene")
            eg_mr["egene"] = eg_mr["egene"].str.strip()
            eg_mr = eg_mr[eg_mr["egene"] != ""]
            hl_mr = eg_mr[eg_mr["egene"].str.startswith("HLA-")]
            for gene, n_inst in hl_mr.groupby("egene")["rsid"].nunique().items():
                mr_egene_rows.append({
                    "tissue": row.tissue,
                    "tissue_file": row.tissue_file,
                    "category": row.category,
                    "HLA_egene": gene,
                    "n_MR_instruments": int(n_inst),
                    "instruments": ";".join(sorted(hl_mr.loc[hl_mr["egene"] == gene, "rsid"].unique())),
                })

        for matrix_name, frame in [("background", base), ("mr", mr_sub)]:
            if frame.empty:
                continue
            eg = frame.assign(egene=frame["gtex_egenes"].fillna("").str.split(";")).explode("egene")
            eg["egene"] = eg["egene"].str.strip()
            eg = eg[eg["egene"] != ""]
            for gene, n_var in eg[eg["egene"].str.startswith("HLA-")].groupby("egene")["key"].nunique().items():
                matched_rows.append({"matrix": matrix_name, "tissue": row.tissue, "gene": gene, "n": int(n_var)})
            n_nonhla = int(eg.loc[~eg["egene"].str.startswith("HLA-"), "key"].nunique())
            if n_nonhla > 0:
                matched_rows.append({"matrix": matrix_name, "tissue": row.tissue, "gene": NONHLA_ROW, "n": n_nonhla})

    pd.DataFrame(mr_egene_rows).to_csv(out_dir / "mr_hla_egene_by_tissue.csv", index=False)
    pd.DataFrame(matched_rows).to_csv(out_dir / "matched_hla_egene_by_tissue.csv", index=False)
    print(f"Wrote MR-HLA tables ({len(inst_summary)} distinct MR instruments, {len(matched_rows)} matched cells).")


if __name__ == "__main__":
    main()
