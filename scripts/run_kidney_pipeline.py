"""Run kidney subset pipeline (smoke test for new notebook cells)."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "figures"
FIGURES.mkdir(exist_ok=True)

metadata = pd.read_csv(ROOT / "metadata.csv")
kidney_metadata = metadata[
    metadata["sample_id"].isin(
        ["8418-ML-1", "8418-ML-2", "8418-ML-3", "8418-ML-4"]
    )
].copy()
raw_dir = ROOT / "data" / "raw"


def load_10x_sample(row, raw_dir=raw_dir):
    geo = row["geo_accession"]
    sample = row["sample_id"]
    prefix = f"{geo}_{sample}_"
    adata_sample = sc.read_10x_mtx(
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
        adata_sample.obs[col] = row[col]
    adata_sample.obs_names = [f"{sample}_{b}" for b in adata_sample.obs_names]
    return adata_sample


kidney_adatas = [load_10x_sample(row) for _, row in kidney_metadata.iterrows()]
adata_kidney = kidney_adatas[0].concatenate(
    kidney_adatas[1:],
    batch_key="batch",
    batch_categories=kidney_metadata["sample_id"].tolist(),
)

adata_kidney.var["mt"] = adata_kidney.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata_kidney, qc_vars=["mt"], percent_top=None, inplace=True)

adata_kidney_filtered = adata_kidney[
    (adata_kidney.obs["n_genes_by_counts"] > 200)
    & (adata_kidney.obs["n_genes_by_counts"] < 6000)
    & (adata_kidney.obs["pct_counts_mt"] < 25)
].copy()

adata_kidney_filtered.raw = adata_kidney_filtered.copy()
sc.pp.normalize_total(adata_kidney_filtered, target_sum=1e4)
sc.pp.log1p(adata_kidney_filtered)
sc.pp.highly_variable_genes(
    adata_kidney_filtered, min_mean=0.0125, max_mean=3, min_disp=0.5
)
adata_kidney_hvg = adata_kidney_filtered[
    :, adata_kidney_filtered.var["highly_variable"]
].copy()

sc.pp.scale(adata_kidney_hvg, max_value=10)
sc.tl.pca(adata_kidney_hvg, svd_solver="arpack")
sc.pp.neighbors(adata_kidney_hvg, n_neighbors=15, n_pcs=30)
sc.tl.umap(adata_kidney_hvg)
sc.tl.leiden(adata_kidney_hvg, resolution=0.5)

sc.pl.umap(
    adata_kidney_hvg,
    color=["leiden", "tmre", "timepoint", "sample_id"],
    wspace=0.4,
    show=False,
)
plt.savefig(FIGURES / "kidney_umap_overview.png", dpi=150, bbox_inches="tight")
plt.close()

sc.tl.rank_genes_groups(
    adata_kidney_hvg,
    groupby="tmre",
    groups=["high"],
    reference="low",
    method="wilcoxon",
)
adata_kidney_de = adata_kidney_hvg.copy()
exclude = (
    adata_kidney_de.var_names.str.startswith("RPL")
    | adata_kidney_de.var_names.str.startswith("RPS")
    | adata_kidney_de.var_names.str.startswith("MT-")
)
adata_kidney_de = adata_kidney_de[:, ~exclude].copy()
sc.tl.rank_genes_groups(
    adata_kidney_de,
    groupby="tmre",
    groups=["high"],
    reference="low",
    method="wilcoxon",
    use_raw=False,
)
markers = sc.get.rank_genes_groups_df(adata_kidney_de, group="high")
markers.to_csv(FIGURES / "kidney_tmre_high_vs_low_marker_genes_filtered.csv", index=False)

sc.tl.rank_genes_groups(
    adata_kidney_de,
    groupby="timepoint",
    groups=["Post-treatment"],
    reference="Pre-treatment",
    method="wilcoxon",
    use_raw=False,
)
tp = sc.get.rank_genes_groups_df(adata_kidney_de, group="Post-treatment")
tp.to_csv(FIGURES / "kidney_post_vs_pre_marker_genes_filtered.csv", index=False)

print("cells after QC:", adata_kidney_filtered.n_obs)
print("top TMRE-high genes:", markers.head(5)["names"].tolist())
print("wrote figures to", FIGURES)
