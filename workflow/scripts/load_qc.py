"""Load 10x samples from metadata subset and apply QC filters."""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import scanpy as sc


def load_10x_sample(row: pd.Series, raw_dir: Path) -> sc.AnnData:
    prefix = f"{row['geo_accession']}_{row['sample_id']}_"
    adata = sc.read_10x_mtx(
        raw_dir,
        var_names="gene_symbols",
        cache=True,
        prefix=prefix,
    )
    for col in [
        "geo_accession",
        "sample_id",
        "cancer_type",
        "timepoint",
        "tmre",
        "response",
        "patient",
    ]:
        adata.obs[col] = row[col]
    adata.obs_names = [f"{row['sample_id']}_{b}" for b in adata.obs_names]
    return adata


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--raw-dir", type=Path, required=True)
    parser.add_argument("--sample-ids", required=True, help="Comma-separated or 'all'")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--min-genes", type=int, default=200)
    parser.add_argument("--max-genes", type=int, default=6000)
    parser.add_argument("--max-pct-mt", type=float, default=25.0)
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=None,
        help="Scanpy cache directory (default: scanpy default ./cache)",
    )
    args = parser.parse_args()

    if args.cache_dir is not None:
        args.cache_dir.mkdir(parents=True, exist_ok=True)
        sc.settings.cachedir = str(args.cache_dir)

    metadata = pd.read_csv(args.metadata)
    if args.sample_ids.strip().lower() == "all":
        subset = metadata.copy()
    else:
        ids = [s.strip() for s in args.sample_ids.split(",") if s.strip()]
        subset = metadata[metadata["sample_id"].isin(ids)].copy()

    if subset.empty:
        raise ValueError("No samples matched the provided sample_ids filter.")

    adatas = [load_10x_sample(row, args.raw_dir) for _, row in subset.iterrows()]
    adata = adatas[0].concatenate(
        adatas[1:],
        batch_key="batch",
        batch_categories=subset["sample_id"].tolist(),
    )

    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, inplace=True)

    adata = adata[
        (adata.obs["n_genes_by_counts"] > args.min_genes)
        & (adata.obs["n_genes_by_counts"] < args.max_genes)
        & (adata.obs["pct_counts_mt"] < args.max_pct_mt)
    ].copy()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    adata.write(args.output)
    print(f"QC complete: {adata.n_obs} cells, {subset.shape[0]} libraries -> {args.output}")


if __name__ == "__main__":
    main()
