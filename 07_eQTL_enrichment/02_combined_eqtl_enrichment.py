#!/usr/bin/env python3
"""17-tissue combined cis-eQTL enrichment (13 GTEx v8 + 4 external large-N datasets).

Harmonizes Broadaway et al. (2024) liver, Brotman et al. (2025) subcutaneous adipose, and
Liu et al. (2025; Susztak Lab) kidney tubule and glomeruli cis-eQTL catalogues to autosomal
biallelic SNV keys on GRCh38 (lifting GRCh37 coordinates via a local UCSC hg19ToHg38 chain),
caches GRCh38 key sets, and computes common-universe hypergeometric enrichment across all 17
datasets. Supports genome-wide P < 5e-8 thresholding for marginal files (default, matching
Figure 4a) or two-pass Benjamini-Hochberg FDR < 0.01 (--external-mode fdr01).
"""

import argparse
import array
import gzip
import io
import os
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from pyliftover import LiftOver
from scipy.stats import hypergeom


AUTOSOMES = {str(c) for c in range(1, 23)}


def norm_keys(variant_ids: pd.Series) -> pd.Series:
    parts = variant_ids.astype(str).str.split("_", expand=True)
    chrom = parts[0].str.replace("^chr", "", regex=True)
    lo = np.where(parts[2] <= parts[3], parts[2], parts[3])
    hi = np.where(parts[2] <= parts[3], parts[3], parts[2])
    return pd.Series(chrom + ":" + parts[1] + ":" + lo + "_" + hi, index=variant_ids.index)


def key_parts(chrom: str, pos: str, ref: str, alt: str) -> str:
    lo, hi = (ref, alt) if ref <= alt else (alt, ref)
    return f"{chrom}:{pos}:{lo}_{hi}"


def read_table(path: Path, usecols=None) -> pd.DataFrame:
    suffix = path.suffix.lower()
    if suffix in {".xlsx", ".xls"}:
        return pd.read_excel(path, dtype=str, usecols=usecols)
    sep = "\t" if suffix in {".tsv", ".txt"} else ","
    return pd.read_csv(path, sep=sep, dtype=str, usecols=usecols)


def load_gz_keys(path: Path) -> set:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return {line.strip() for line in handle if line.strip()}


def save_gz_keys(path: Path, keys: set) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write("\n".join(sorted(keys)))


def find_existing_file(search_dirs, candidates) -> Path:
    for directory in search_dirs:
        if directory is None or not directory.exists():
            continue
        for name in candidates:
            cand = directory / name
            if cand.exists():
                return cand
    searched = ", ".join(str(d) for d in search_dirs if d is not None)
    raise FileNotFoundError(f"Could not find any of {candidates} in [{searched}]")


def detect_build(sample, ref37: set, ref38: set) -> str:
    if not ref37 or not ref38 or not sample:
        return "37"
    sample_set = set(sample)
    return "37" if len(sample_set & ref37) >= len(sample_set & ref38) else "38"


def lift_sorted_keys(keys_set: set, build: str, lo: LiftOver) -> set:
    """Convert autosomal biallelic 'chr:pos:a1_a2' keys from GRCh37 to GRCh38."""
    if build == "38":
        return {k for k in keys_set if k.split(":")[0] in AUTOSOMES}
    out = set()
    for key in keys_set:
        chrom, pos, alleles = key.split(":")
        if chrom not in AUTOSOMES:
            continue
        a, b = alleles.split("_")
        if len(a) != 1 or len(b) != 1:
            continue
        res = lo.convert_coordinate(f"chr{chrom}", int(pos) - 1)
        if not res:
            continue
        c38 = res[0][0].replace("chr", "")
        if c38 in AUTOSOMES:
            out.add(key_parts(c38, str(res[0][1] + 1), a, b))
    return out


def iter_marginal_streams(source_path: Path):
    """Yield (member_name, text_stream) from a .tar.gz archive or a directory of per-chr files."""
    if source_path.is_dir():
        for fp in sorted(source_path.iterdir()):
            if not fp.is_file():
                continue
            opener = gzip.open if fp.suffix == ".gz" else open
            with opener(fp, "rt", encoding="utf-8") as handle:
                yield fp.name, handle
        return

    with tarfile.open(source_path, "r:gz") as tf:
        while True:
            mem = tf.next()
            if mem is None:
                break
            if not mem.isfile():
                continue
            fobj = tf.extractfile(mem)
            if fobj is None:
                continue
            yield mem.name, io.TextIOWrapper(fobj, encoding="utf-8")


def load_kidney_ase(fpath: Path, ref37: set, ref38: set, lo: LiftOver) -> set:
    sig_keys = set()
    sample = []
    opener = gzip.open if fpath.suffix == ".gz" else open
    with opener(fpath, "rt", encoding="utf-8") as handle:
        hdr = handle.readline().rstrip("\n").split("\t")
        ci = hdr.index("Chromosome")
        pi = hdr.index("SNP_position") if "SNP_position" in hdr else hdr.index("POS")
        ri = hdr.index("Ref_allele") if "Ref_allele" in hdr else hdr.index("REF")
        ai = hdr.index("Alt_allele") if "Alt_allele" in hdr else hdr.index("ALT")
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            chrom = parts[ci].replace("chr", "")
            if len(sample) < 2000:
                sample.append((chrom, parts[pi]))
            if chrom not in AUTOSOMES or len(parts[ri]) != 1 or len(parts[ai]) != 1:
                continue
            sig_keys.add(key_parts(chrom, parts[pi], parts[ri].upper(), parts[ai].upper()))
    build = detect_build(sample, ref37, ref38)
    print(f"  kidney {fpath.name}: {len(sig_keys):,} unique variants (GRCh{build})")
    return lift_sorted_keys(sig_keys, build, lo)


def load_marginal_pval(
    source_path: Path, chr_col: str, pos_col: str, ref_col: str, alt_col: str, pval_col: str,
    threshold: float, ref37: set, ref38: set, lo: LiftOver,
) -> set:
    sig_keys = set()
    sample = []
    for name, txt in iter_marginal_streams(source_path):
        hdr = txt.readline().rstrip("\n").split("\t")
        ci, pi = hdr.index(chr_col), hdr.index(pos_col)
        ri, ai, vi = hdr.index(ref_col), hdr.index(alt_col), hdr.index(pval_col)
        kept = 0
        for line in txt:
            parts = line.rstrip("\n").split("\t")
            try:
                if float(parts[vi]) >= threshold:
                    continue
            except (ValueError, IndexError):
                continue
            chrom = parts[ci].replace("chr", "")
            if len(sample) < 3000:
                sample.append((chrom, parts[pi]))
            if chrom not in AUTOSOMES or len(parts[ri]) != 1 or len(parts[ai]) != 1:
                continue
            sig_keys.add(key_parts(chrom, parts[pi], parts[ri].upper(), parts[ai].upper()))
            kept += 1
        print(f"    {name}: kept {kept:,} rows (P < {threshold:g})")
    build = detect_build(sample, ref37, ref38)
    print(f"  marginal {source_path.name}: {len(sig_keys):,} unique variants (GRCh{build})")
    return lift_sorted_keys(sig_keys, build, lo)


def load_marginal_fdr(
    source_path: Path, chr_col: str, pos_col: str, ref_col: str, alt_col: str, pval_col: str,
    alpha: float, ref37: set, ref38: set, lo: LiftOver,
) -> set:
    """Two-pass bounded-memory Benjamini-Hochberg FDR < alpha over all tested cis pairs."""
    m_total = 0
    small = array.array("d")
    sample = []
    for name, txt in iter_marginal_streams(source_path):
        hdr = txt.readline().rstrip("\n").split("\t")
        ci, pi, vi = hdr.index(chr_col), hdr.index(pos_col), hdr.index(pval_col)
        for line in txt:
            parts = line.rstrip("\n").split("\t")
            try:
                pv = float(parts[vi])
            except (ValueError, IndexError):
                continue
            m_total += 1
            if pv <= alpha:
                small.append(pv)
            if len(sample) < 3000:
                sample.append((parts[ci].replace("chr", ""), parts[pi]))
        print(f"    [pass1] {name}: cumulative tests={m_total:,}, p<={alpha:g} kept={len(small):,}")

    arr = np.frombuffer(small, dtype=np.float64).copy()
    arr.sort()
    if arr.size == 0 or m_total == 0:
        return set()
    ranks = np.arange(1, arr.size + 1, dtype=np.float64)
    passing = arr <= (ranks / m_total * alpha)
    if not passing.any():
        return set()
    i_max = int(np.nonzero(passing)[0].max()) + 1
    pstar = float(arr[i_max - 1])
    build = detect_build(sample, ref37, ref38)
    print(f"  marginal {source_path.name}: m={m_total:,}, BH FDR<{alpha:g} -> {i_max:,} pairs (p*={pstar:.3e}, GRCh{build})")

    sig_keys = set()
    for _, txt in iter_marginal_streams(source_path):
        hdr = txt.readline().rstrip("\n").split("\t")
        ci, pi = hdr.index(chr_col), hdr.index(pos_col)
        ri, ai, vi = hdr.index(ref_col), hdr.index(alt_col), hdr.index(pval_col)
        for line in txt:
            parts = line.rstrip("\n").split("\t")
            try:
                pv = float(parts[vi])
            except (ValueError, IndexError):
                continue
            if pv > pstar:
                continue
            chrom = parts[ci].replace("chr", "")
            if chrom not in AUTOSOMES or len(parts[ri]) != 1 or len(parts[ai]) != 1:
                continue
            sig_keys.add(key_parts(chrom, parts[pi], parts[ri].upper(), parts[ai].upper()))
    return lift_sorted_keys(sig_keys, build, lo)


def compute_enrichment(pqtl_keys: set, catalogues: list) -> tuple:
    n_pqtl = len(pqtl_keys)
    universe = set(pqtl_keys)
    for item in catalogues:
        universe |= item["keys"]
    n_universe = len(universe)

    rows = []
    for item in catalogues:
        t_keys = item["keys"]
        a = len(pqtl_keys & t_keys)
        b = n_pqtl - a
        c = len(t_keys) - a
        d = n_universe - a - b - c
        expected = len(t_keys) / n_universe * n_pqtl if n_universe > 0 else 0.0
        fold = a / expected if expected > 0 else np.inf
        logp = float(hypergeom.logsf(a - 1, n_universe, len(t_keys), n_pqtl)) if a > 0 else 0.0
        odds = (a * d) / (b * c) if (b * c) > 0 else np.inf
        row = {
            "tissue": item["tissue"],
            "source": item["source"],
            "n_samples": item["n_samples"],
            "n_eqtl_variants": len(t_keys),
            "n_pqtl_overlap": a,
            "pct_pqtl_overlap": 100.0 * a / n_pqtl if n_pqtl > 0 else 0.0,
            "fold_enrichment": fold,
            "odds_ratio": odds,
            "neglog10_p": -logp / np.log(10.0) if a > 0 else 0.0,
        }
        if "category" in item:
            row["category"] = item["category"]
        rows.append(row)
    return pd.DataFrame(rows), n_universe


def parse_args() -> argparse.Namespace:
    ref_root = Path(os.environ.get("PROLONG_REF_DIR", "ref"))
    out_root = Path(os.environ.get("PROLONG_OUT_DIR", "output"))
    pqtl_out = Path(os.environ.get("PQTL_OUT_DIR", str(out_root / "03_pQTL")))
    eqtl_root = Path(os.environ.get("EQTL_PUBLIC_DIR", str(ref_root / "eQTL")))
    default_out = Path(os.environ.get("EQTL_ENRICH_OUT_DIR", str(out_root / "07_eQTL_enrichment")))
    default_chain = Path(os.environ.get("CHAIN_HG19_TO_HG38", str(ref_root / "liftover" / "hg19ToHg38.over.chain")))

    parser = argparse.ArgumentParser(
        description="Combined 17-tissue (13 GTEx v8 + 4 external) cis-eQTL enrichment under a shared universe."
    )
    parser.add_argument("--pqtl-file", type=Path, default=pqtl_out / "PROLONG_significant_pQTLs_GRCh38_genenames.xlsx")
    parser.add_argument("--eqtl-dir", type=Path, default=eqtl_root, help="Root directory containing external eQTL datasets.")
    parser.add_argument("--chain-file", type=Path, default=default_chain, help="Local UCSC hg19ToHg38.over.chain file.")
    parser.add_argument("--out-dir", type=Path, default=default_out)
    parser.add_argument(
        "--external-mode",
        choices=["pval", "fdr01"],
        default="pval",
        help="Cutoff for Broadaway/Brotman marginal files: 'pval' (P < 5e-8, Fig. 4a) or 'fdr01' (global BH FDR < 0.01).",
    )
    parser.add_argument("--pval-threshold", type=float, default=5e-8)
    parser.add_argument("--fdr-alpha", type=float, default=0.01)
    parser.add_argument("--rebuild", action="store_true", help="Ignore cached external GRCh38 key sets.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    out_dir = args.out_dir
    gtex_cache_dir = out_dir / "gtex_keys_cache"
    cache_subdir = "external_cache_fdr01" if args.external_mode == "fdr01" else "external_cache"
    ext_cache_dir = out_dir / cache_subdir
    ext_cache_dir.mkdir(parents=True, exist_ok=True)

    if not (out_dir / "pqtl_variant_keys.txt").exists():
        raise FileNotFoundError("Missing pqtl_variant_keys.txt; run 01_gtex_eqtl_enrichment.py first.")
    if not args.chain_file.exists():
        raise FileNotFoundError(f"Missing UCSC liftover chain file: {args.chain_file}")

    pqtl_keys = set((out_dir / "pqtl_variant_keys.txt").read_text(encoding="utf-8").splitlines()) - {""}
    ref37, ref38 = set(), set()
    if args.pqtl_file.exists():
        pq_cols = read_table(args.pqtl_file)
        if {"CHR", "BP_GRCh37", "CHR_hg38", "BP_hg38"}.issubset(pq_cols.columns):
            ref37 = set(zip(pq_cols["CHR"].astype(str), pq_cols["BP_GRCh37"].astype(str)))
            ref38 = set(zip(pq_cols["CHR_hg38"].astype(str), pq_cols["BP_hg38"].astype(str)))

    lo = LiftOver(str(args.chain_file))

    def cached_external(stem: str, builder) -> set:
        fp = ext_cache_dir / f"{stem}.txt.gz"
        if fp.exists() and not args.rebuild:
            ks = load_gz_keys(fp)
            print(f"  [{stem}] loaded cache: {len(ks):,} GRCh38 keys")
            return ks
        ks = builder()
        save_gz_keys(fp, ks)
        print(f"  [{stem}] built and cached: {len(ks):,} GRCh38 keys")
        return ks

    def load_marginal(source_path, chr_col, pos_col, ref_col, alt_col, pval_col):
        if args.external_mode == "fdr01":
            return load_marginal_fdr(
                source_path, chr_col, pos_col, ref_col, alt_col, pval_col,
                args.fdr_alpha, ref37, ref38, lo,
            )
        return load_marginal_pval(
            source_path, chr_col, pos_col, ref_col, alt_col, pval_col,
            args.pval_threshold, ref37, ref38, lo,
        )

    ext_root = args.eqtl_dir
    liver_path = find_existing_file(
        [ext_root, ext_root / "downloads", ext_root / "Broadaway2024"],
        ["Liver_eQTL_Meta_Marginal_20240530.tar.gz", "Liver_eQTL"],
    )
    adipose_path = find_existing_file(
        [ext_root, ext_root / "downloads", ext_root / "Brotman2025"],
        ["marginal_byChr_AllAncestry.tar.gz", "Adipose_tissue_marginal_byChr_AllAncestry"],
    )
    tubule_path = find_existing_file(
        [ext_root, ext_root / "downloads", ext_root / "Susztak"],
        [
            "ASE_RASQUAL_613_Tubule_Significant_Associations.txt.gz",
            "Kidney_ASE_RASQUAL_613_Tubule_Significant_Associations.txt.gz",
        ],
    )
    glom_path = find_existing_file(
        [ext_root, ext_root / "downloads", ext_root / "Susztak"],
        [
            "ASE_RASQUAL_522_Glomeruli_Significant_Associations.txt.gz",
            "Kidney_ASE_RASQUAL_522_Glomeruli_Significant_Associations.txt.gz",
        ],
    )

    ext_specs = [
        ("Liver (Broadaway)", "Liver", "Broadaway 2024 meta", 1022, "liver_broadaway",
         lambda: load_marginal(liver_path, "CHR", "POS", "NEA", "EA", "PVAL")),
        ("Adipose (Brotman)", "Adipose", "Brotman 2025 meta", 2344, "adipose_brotman",
         lambda: load_marginal(adipose_path, "chr", "pos", "ref", "alt", "pval")),
        ("Kidney tubule (Susztak)", "Kidney", "Susztak tubule ASE", 613, "kidney_tubule",
         lambda: load_kidney_ase(tubule_path, ref37, ref38, lo)),
        ("Kidney glomeruli (Susztak)", "Kidney", "Susztak glomeruli ASE", 522, "kidney_glomeruli",
         lambda: load_kidney_ase(glom_path, ref37, ref38, lo)),
    ]

    ext_keys_map = {}
    for _, _, _, _, stem, builder in ext_specs:
        ext_keys_map[stem] = cached_external(stem, builder)

    # Load all 13 cached GTEx tissues from step 01
    gtex_meta = pd.read_csv(out_dir / "fold_enrichment_with_samplesize.csv")
    gtex_cats = []
    gtex_by_stem = {}
    for row in gtex_meta.itertuples():
        cpath = gtex_cache_dir / f"{row.tissue_file}.txt.gz"
        if not cpath.exists():
            raise FileNotFoundError(f"Missing GTEx key cache {cpath}; run 01_gtex_eqtl_enrichment.py first.")
        keys = load_gz_keys(cpath)
        gtex_by_stem[row.tissue_file] = (int(row.n_gtex_samples), keys)
        gtex_cats.append({
            "tissue": row.tissue,
            "category": row.category,
            "source": "GTEx",
            "n_samples": int(row.n_gtex_samples),
            "keys": keys,
        })

    # 1. GTEx vs external large-N comparison for Liver, Adipose, and Kidney
    compare_cats = []
    for gtex_stem, organ_label, gtex_src in [
        ("Liver", "Liver", "GTEx v8"),
        ("Adipose_Subcutaneous", "Adipose", "GTEx v8"),
        ("Kidney_Cortex", "Kidney", "GTEx v8 (cortex)"),
    ]:
        if gtex_stem in gtex_by_stem:
            n_donors, keys = gtex_by_stem[gtex_stem]
            compare_cats.append({"tissue": organ_label, "source": gtex_src, "n_samples": n_donors, "keys": keys})
    for _, category, src_label, n_samples, stem, _ in ext_specs:
        compare_cats.append({"tissue": category, "source": src_label, "n_samples": n_samples, "keys": ext_keys_map[stem]})

    comp_df, n_comp_u = compute_enrichment(pqtl_keys, compare_cats)
    suffix = "_FDR01" if args.external_mode == "fdr01" else ""
    comp_df.to_csv(out_dir / f"external_eqtl_comparison{suffix}.csv", index=False)

    # 2. Combined 17-tissue enrichment under one shared background universe
    combined_cats = list(gtex_cats)
    for disp, category, _, n_samples, stem, _ in ext_specs:
        combined_cats.append({
            "tissue": disp,
            "category": category,
            "source": "external",
            "n_samples": n_samples,
            "keys": ext_keys_map[stem],
        })

    comb_df, n_comb_u = compute_enrichment(pqtl_keys, combined_cats)
    comb_cols = [
        "tissue", "category", "source", "n_samples", "n_eqtl_variants",
        "n_pqtl_overlap", "pct_pqtl_overlap", "fold_enrichment", "neglog10_p",
    ]
    comb_df = comb_df[comb_cols].sort_values("fold_enrichment", ascending=False).reset_index(drop=True)
    comb_df.to_csv(out_dir / f"combined_fold_vs_significance{suffix}.csv", index=False)

    print(f"Comparison universe |U| = {n_comp_u:,}; combined 17-tissue universe |U| = {n_comb_u:,}")


if __name__ == "__main__":
    main()
