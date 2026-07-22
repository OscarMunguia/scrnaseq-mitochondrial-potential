"""Normalize, HVG selection, Harmony integration, UMAP, and Leiden clustering."""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-h5ad", type=Path, required=True)
    parser.add_argument("--output-umap", type=Path, required=True)
    parser.add_argument("--harmony-key", default="sample_id")
    parser.add_argument("--n-neighbors", type=int, default=15)
    parser.add_argument("--n-pcs", type=int, default=30)
    parser.add_argument("--leiden-resolution", type=float, default=0.5)
    args = parser.parse_args()

    adata = sc.read_h5ad(args.input)

    adata.raw = adata.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)

    adata_hvg = adata[:, adata.var["highly_variable"]].copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        sc.pp.scale(adata_hvg, max_value=10)

    sc.tl.pca(adata_hvg, svd_solver="arpack")
    sc.external.pp.harmony_integrate(adata_hvg, key=args.harmony_key)
    sc.pp.neighbors(adata_hvg, use_rep="X_pca_harmony", n_neighbors=args.n_neighbors, n_pcs=args.n_pcs)
    sc.tl.umap(adata_hvg)
    sc.tl.leiden(adata_hvg, resolution=args.leiden_resolution)

    args.output_h5ad.parent.mkdir(parents=True, exist_ok=True)
    args.output_umap.parent.mkdir(parents=True, exist_ok=True)

    adata_save = adata_hvg.copy()
    adata_save.raw = None
    adata_save.write(args.output_h5ad, compression="gzip")

    sc.pl.umap(
        adata_hvg,
        color=["leiden", "tmre", "cancer_type", "sample_id", "timepoint"],
        wspace=0.5,
        show=False,
    )
    plt.savefig(args.output_umap, dpi=300, bbox_inches="tight")
    plt.close()

    print(f"Integration complete -> {args.output_h5ad}, {args.output_umap}")


if __name__ == "__main__":
    main()
