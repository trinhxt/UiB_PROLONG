#!/usr/bin/env python3
"""Power-matched (size-equalized top-K) 17-tissue cis-eQTL enrichment (Figure 4a).

Restricts each of the 17 tissue cis-eQTL datasets (13 GTEx v8 + 4 external large-N studies)
to its top K most significant unique variants ranked by minimum nominal P value within each
dataset, where K equals the smallest full catalogue size (GTEx kidney cortex, 76,365 variants).
Computes power-matched fold-enrichment and one-sided hypergeometric -log10(P) against the
shared 17-dataset background universe.
"""

import argparse
import gzip
import heapq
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


def iter_marginal_streams(source_path: Path):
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


def lift_in_pval_order(items: list, top_k: int, lo: LiftOver, already_hg38: bool = False) -> set:
    """Take top_k autosomal biallelic GRCh38 SNVs in ascending P order (lifting GRCh37 if needed)."""
    items.sort(key=lambda x: x[0])
    out = set()
    for _, key in items:
        chrom, pos, alleles = key.split(":")
        a, b = alleles.split("_")
        if chrom not in AUTOSOMES or len(a) != 1 or len(b) != 1:
            continue
        if already_hg38:
            out.add(key)
        else:
            res = lo.convert_coordinate(f"chr{chrom}", int(pos) - 1)
            if not res:
                continue
            c38 = res[0][0].replace("chr", "")
            if c38 not in AUTOSOMES:
                continue
            out.add(key_parts(c38, str(res[0][1] + 1), a, b))
        if len(out) >= top_k:
            break
    return out


def is_already_hg38(raw_keys: list, full_hg38_keys: set) -> bool:
    if not raw_keys or not full_hg38_keys:
        return False
    sample = raw_keys[:2000]
    return sum(1 for k in sample if k in full_hg38_keys) >= 0.5 * len(sample)


def gtex_topk(tissue_file: str, gtex_dir: Path, pm_cache_dir: Path, top_k: int, rebuild: bool) -> set:
    cpath = pm_cache_dir / f"{tissue_file}_top{top_k}.txt.gz"
    if cpath.exists() and not rebuild:
        return load_gz_keys(cpath)
    fpath = gtex_dir / f"{tissue_file}.v8.signif_variant_gene_pairs.txt.gz"
    df = pd.read_csv(fpath, sep="\t", usecols=["variant_id", "pval_nominal"], compression="gzip")
    df["key"] = norm_keys(df["variant_id"])
    best = df.groupby("key")["pval_nominal"].min()
    keys = set(best.nsmallest(top_k).index)
    save_gz_keys(cpath, keys)
    return keys


def ext_marginal_topk(
    stem: str, source_path: Path, chr_col: str, pos_col: str, ref_col: str, alt_col: str,
    pval_col: str, pm_cache_dir: Path, top_k: int, lo: LiftOver, prefilter_thr: float,
    full_hg38_keys: set, rebuild: bool,
) -> set:
    cpath = pm_cache_dir / f"{stem}_top{top_k}.txt.gz"
    if cpath.exists() and not rebuild:
        return load_gz_keys(cpath)
    best = {}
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
            if prefilter_thr is not None and pv >= prefilter_thr:
                continue
            chrom = parts[ci].replace("chr", "")
            if chrom not in AUTOSOMES or len(parts[ri]) != 1 or len(parts[ai]) != 1:
                continue
            key = key_parts(chrom, parts[pi], parts[ri].upper(), parts[ai].upper())
            if key not in best or pv < best[key]:
                best[key] = pv
    cand = heapq.nsmallest(int(top_k * 1.4), best.items(), key=lambda x: x[1])
    already_38 = is_already_hg38([k for k, _ in cand], full_hg38_keys)
    keys = lift_in_pval_order([(pv, k) for k, pv in cand], top_k, lo, already_hg38=already_38)
    save_gz_keys(cpath, keys)
    return keys


def kidney_topk(
    stem: str, fpath: Path, pm_cache_dir: Path, top_k: int, lo: LiftOver,
    full_hg38_keys: set, rebuild: bool,
) -> set:
    cpath = pm_cache_dir / f"{stem}_top{top_k}.txt.gz"
    if cpath.exists() and not rebuild:
        return load_gz_keys(cpath)
    best = {}
    opener = gzip.open if fpath.suffix == ".gz" else open
    with opener(fpath, "rt", encoding="utf-8") as handle:
        hdr = handle.readline().rstrip("\n").split("\t")
        ci = hdr.index("Chromosome")
        pi = hdr.index("SNP_position") if "SNP_position" in hdr else hdr.index("POS")
        ri = hdr.index("Ref_allele") if "Ref_allele" in hdr else hdr.index("REF")
        ai = hdr.index("Alt_allele") if "Alt_allele" in hdr else hdr.index("ALT")
        vi = hdr.index("Pvalue")
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            chrom = parts[ci].replace("chr", "")
            if chrom not in AUTOSOMES or len(parts[ri]) != 1 or len(parts[ai]) != 1:
                continue
            try:
                pv = float(parts[vi])
            except (ValueError, IndexError):
                continue
            key = key_parts(chrom, parts[pi], parts[ri].upper(), parts[ai].upper())
            if key not in best or pv < best[key]:
                best[key] = pv
    cand = heapq.nsmallest(int(top_k * 1.4), best.items(), key=lambda x: x[1])
    already_38 = is_already_hg38([k for k, _ in cand], full_hg38_keys)
    keys = lift_in_pval_order([(pv, k) for k, pv in cand], top_k, lo, already_hg38=already_38)
    save_gz_keys(cpath, keys)
    return keys


def resolve_default_gtex_dir() -> Path:
    env_gtex = os.environ.get("GTEX_EQTL_DIR", "")
    if env_gtex:
        return Path(env_gtex)
    ref_root = Path(os.environ.get("PROLONG_REF_DIR", "ref"))
    eqtl_root = Path(os.environ.get("EQTL_PUBLIC_DIR", str(ref_root / "eQTL")))
    cand_v8 = eqtl_root / "GTEx_v8"
    return cand_v8 if cand_v8.is_dir() else eqtl_root / "GTEx"


def parse_args() -> argparse.Namespace:
    ref_root = Path(os.environ.get("PROLONG_REF_DIR", "ref"))
    out_root = Path(os.environ.get("PROLONG_OUT_DIR", "output"))
    eqtl_root = Path(os.environ.get("EQTL_PUBLIC_DIR", str(ref_root / "eQTL")))
    default_out = Path(os.environ.get("EQTL_ENRICH_OUT_DIR", str(out_root / "07_eQTL_enrichment")))
    default_chain = Path(os.environ.get("CHAIN_HG19_TO_HG38", str(ref_root / "liftover" / "hg19ToHg38.over.chain")))

    parser = argparse.ArgumentParser(
        description="Power-matched top-K 17-tissue cis-eQTL enrichment (Figure 4a)."
    )
    parser.add_argument("--gtex-dir", type=Path, default=resolve_default_gtex_dir())
    parser.add_argument("--eqtl-dir", type=Path, default=eqtl_root)
    parser.add_argument("--chain-file", type=Path, default=default_chain)
    parser.add_argument("--out-dir", type=Path, default=default_out)
    parser.add_argument("--external-mode", choices=["pval", "fdr01"], default="pval")
    parser.add_argument("--pval-threshold", type=float, default=5e-8)
    parser.add_argument("--rebuild", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    out_dir = args.out_dir
    gtex_cache_dir = out_dir / "gtex_keys_cache"
    ext_cache_dir = out_dir / ("external_cache_fdr01" if args.external_mode == "fdr01" else "external_cache")
    pm_cache_dir = out_dir / "powermatch_cache"
    pm_cache_dir.mkdir(parents=True, exist_ok=True)

    if not args.chain_file.exists():
        raise FileNotFoundError(f"Missing UCSC liftover chain file: {args.chain_file}")

    pqtl_keys = set((out_dir / "pqtl_variant_keys.txt").read_text(encoding="utf-8").splitlines()) - {""}
    n_pqtl = len(pqtl_keys)
    gtex_meta = pd.read_csv(out_dir / "fold_enrichment_with_samplesize.csv")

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

    external_specs = [
        ("Liver (Broadaway)", "Liver", "Broadaway", 1022, "liver_broadaway", "marginal",
         (liver_path, "CHR", "POS", "NEA", "EA", "PVAL")),
        ("Adipose (Brotman)", "Adipose", "Brotman", 2344, "adipose_brotman", "marginal",
         (adipose_path, "chr", "pos", "ref", "alt", "pval")),
        ("Kidney tubule (Susztak)", "Kidney", "Susztak", 613, "kidney_tubule", "kidney", (tubule_path,)),
        ("Kidney glomeruli (Susztak)", "Kidney", "Susztak", 522, "kidney_glomeruli", "kidney", (glom_path,)),
    ]

    # Reconstruct full shared background universe N and K = smallest full catalogue size
    full_sizes = {}
    ext_full_keys = {}
    universe = set(pqtl_keys)
    for row in gtex_meta.itertuples():
        keys = load_gz_keys(gtex_cache_dir / f"{row.tissue_file}.txt.gz")
        full_sizes[row.tissue] = len(keys)
        universe |= keys
    for disp, _, _, _, stem, _, _ in external_specs:
        cpath = ext_cache_dir / f"{stem}.txt.gz"
        if not cpath.exists():
            raise FileNotFoundError(f"Missing external key cache {cpath}; run 02_combined_eqtl_enrichment.py first.")
        keys = load_gz_keys(cpath)
        ext_full_keys[stem] = keys
        full_sizes[disp] = len(keys)
        universe |= keys

    n_universe = len(universe)
    top_k = min(full_sizes.values())
    smallest_name = min(full_sizes, key=full_sizes.get)
    print(f"Combined background universe |U| = {n_universe:,}; top-K = {top_k:,} ({smallest_name})")
    del universe

    lo = LiftOver(str(args.chain_file))
    matched_rows = []
    for row in gtex_meta.itertuples():
        keys = gtex_topk(row.tissue_file, args.gtex_dir, pm_cache_dir, top_k, args.rebuild)
        matched_rows.append((row.tissue, row.category, "GTEx", int(row.n_gtex_samples), keys))

    prefilter = args.pval_threshold if args.external_mode == "pval" else None
    for disp, cat, src, n_samples, stem, kind, spec_args in external_specs:
        if kind == "marginal":
            keys = ext_marginal_topk(stem, *spec_args, pm_cache_dir, top_k, lo, prefilter, ext_full_keys[stem], args.rebuild)
        else:
            keys = kidney_topk(stem, *spec_args, pm_cache_dir, top_k, lo, ext_full_keys[stem], args.rebuild)
        matched_rows.append((disp, cat, src, n_samples, keys))

    out_rows = []
    for disp, cat, src, n_samples, keys in matched_rows:
        kt = len(keys)
        a = len(pqtl_keys & keys)
        expected = kt / n_universe * n_pqtl if n_universe > 0 else 0.0
        fold = a / expected if expected > 0 else np.inf
        logp = float(hypergeom.logsf(a - 1, n_universe, kt, n_pqtl)) if a > 0 else 0.0
        out_rows.append({
            "tissue": disp,
            "category": cat,
            "source": src,
            "n_samples": n_samples,
            "K_matched": kt,
            "n_pqtl_overlap": a,
            "fold_matched": fold,
            "neglog10_p_matched": -logp / np.log(10.0) if a > 0 else 0.0,
        })

    res = pd.DataFrame(out_rows).sort_values("fold_matched", ascending=False).reset_index(drop=True)
    suffix = "_FDR01" if args.external_mode == "fdr01" else ""
    out_csv = out_dir / f"combined_powermatched{suffix}.csv"
    res.to_csv(out_csv, index=False)
    print(f"Wrote power-matched enrichment table ({len(res)} tissues) to {out_csv}")


if __name__ == "__main__":
    main()
