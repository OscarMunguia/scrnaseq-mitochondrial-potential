"""Wilcoxon TMRE high vs low DE within one cancer_type x timepoint stratum."""
from __future__ import annotations

import argparse
from pathlib import Path

import scanpy as sc


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cancer-type", required=True)
    parser.add_argument("--timepoint", required=True)
    args = parser.parse_args()

    adata = sc.read_h5ad(args.input)
    adata_sub = adata[
        (adata.obs["cancer_type"] == args.cancer_type)
        & (adata.obs["timepoint"] == args.timepoint)
    ].copy()

    if adata_sub.n_obs == 0:
        raise ValueError(f"No cells for {args.cancer_type} / {args.timepoint}")

    exclude = (
        adata_sub.var_names.str.startswith("RPL")
        | adata_sub.var_names.str.startswith("RPS")
        | adata_sub.var_names.str.startswith("MT-")
    )
    adata_de = adata_sub[:, ~exclude].copy()

    sc.tl.rank_genes_groups(
        adata_de,
        groupby="tmre",
        groups=["high"],
        reference="low",
        method="wilcoxon",
        use_raw=False,
    )

    markers = sc.get.rank_genes_groups_df(adata_de, group="high")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    markers.to_csv(args.output, index=False)
    print(f"DE complete: {args.cancer_type} {args.timepoint} -> {args.output}")


if __name__ == "__main__":
    main()
