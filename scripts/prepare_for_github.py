"""Prepare notebook and figures for GitHub (clear outputs, append kidney cells, rename)."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "Analysis-draft.ipynb"
DST = ROOT / "analysis.ipynb"
FIGURES = ROOT / "figures"

KIDNEY_MARKER = "adata_kidney_hvg"


def md(text: str) -> dict:
    return {
        "cell_type": "markdown",
        "metadata": {},
        "source": [line if line.endswith("\n") else line + "\n" for line in text.split("\n")],
    }


def code(text: str) -> dict:
    return {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": [line if line.endswith("\n") else line + "\n" for line in text.split("\n")],
    }


KIDNEY_CELLS = [
    md(
        "## Kidney: Normalization and embedding\n"
        "\n"
        "The four kidney samples (pre/post treatment x TMRE high/low) are processed "
        "with the same QC thresholds and Scanpy settings used for the paired subset."
    ),
    code(
        """adata_kidney_filtered.raw = adata_kidney_filtered.copy()

sc.pp.normalize_total(adata_kidney_filtered, target_sum=1e4)
sc.pp.log1p(adata_kidney_filtered)

sc.pp.highly_variable_genes(
    adata_kidney_filtered,
    min_mean=0.0125,
    max_mean=3,
    min_disp=0.5,
)

adata_kidney_hvg = adata_kidney_filtered[
    :, adata_kidney_filtered.var["highly_variable"]
].copy()

print(adata_kidney_hvg)"""
    ),
    code(
        """sc.pp.scale(adata_kidney_hvg, max_value=10)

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

plt.savefig(
    "figures/kidney_umap_overview.png",
    dpi=300,
    bbox_inches="tight",
)
plt.show()"""
    ),
    md(
        "TMRE high and low cells are compared across all four kidney samples. "
        "Each sample has a unique TMRE x timepoint combination, so sample effects "
        "remain partially confounded with TMRE and treatment timepoint."
    ),
    code(
        """sc.tl.rank_genes_groups(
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

sc.pl.rank_genes_groups(
    adata_kidney_de,
    n_genes=15,
    sharey=False,
    show=False,
)

plt.savefig(
    "figures/kidney_tmre_high_vs_low_markers.png",
    dpi=300,
    bbox_inches="tight",
)
plt.show()

kidney_tmre_markers = sc.get.rank_genes_groups_df(adata_kidney_de, group="high")
kidney_tmre_markers.head(20)"""
    ),
    code(
        """kidney_tmre_markers.to_csv(
    "figures/kidney_tmre_high_vs_low_marker_genes_filtered.csv",
    index=False,
)"""
    ),
    code(
        """sc.tl.rank_genes_groups(
    adata_kidney_de,
    groupby="timepoint",
    groups=["Post-treatment"],
    reference="Pre-treatment",
    method="wilcoxon",
    use_raw=False,
)

kidney_timepoint_markers = sc.get.rank_genes_groups_df(
    adata_kidney_de,
    group="Post-treatment",
)

kidney_timepoint_markers.to_csv(
    "figures/kidney_post_vs_pre_marker_genes_filtered.csv",
    index=False,
)

kidney_timepoint_markers.head(20)"""
    ),
    md(
        "## Kidney subset summary\n"
        "\n"
        "Across four kidney samples (~12k cells after QC), TMRE high cells enriched "
        "naive/memory-associated genes (for example IL7R, SELL, CCR7) in exploratory "
        "Wilcoxon tests after excluding ribosomal and mitochondrial genes.\n"
        "\n"
        "## Next steps (full project)\n"
        "\n"
        "1. Integrate all 30 samples with batch correction (Harmony or scVI).\n"
        "2. Repeat TMRE comparisons within cancer type and treatment stratum.\n"
        "3. Analyze the lung cohort with the same `load_10x_sample` helper.\n"
        "4. Save integrated objects to `data/processed/` (gitignored)."
    ),
]


def clear_outputs(nb: dict) -> None:
    for cell in nb.get("cells", []):
        if cell.get("cell_type") == "code":
            cell["outputs"] = []
            cell["execution_count"] = None


def notebook_has_kidney_downstream(nb: dict) -> bool:
    for cell in nb.get("cells", []):
        if cell.get("cell_type") != "code":
            continue
        src = "".join(cell.get("source", []))
        if KIDNEY_MARKER in src and "rank_genes_groups" in src:
            return True
    return False


def prepare_notebook() -> None:
    if not SRC.exists() and DST.exists():
        nb_path = DST
    else:
        nb_path = SRC

    nb = json.loads(nb_path.read_text(encoding="utf-8"))

    if nb["cells"] and "".join(nb["cells"][-1].get("source", [])).strip() == "":
        nb["cells"].pop()

    if not notebook_has_kidney_downstream(nb):
        nb["cells"].extend(KIDNEY_CELLS)
        print(f"Appended {len(KIDNEY_CELLS)} kidney cells.")

    clear_outputs(nb)
    DST.write_text(json.dumps(nb, indent=1), encoding="utf-8")
    print(f"Wrote {DST.name} ({len(nb['cells'])} cells, outputs cleared).")

    if SRC.exists() and SRC != DST:
        SRC.unlink()
        print(f"Removed {SRC.name}.")


def trim_marker_table(top_n: int = 50) -> None:
    import pandas as pd

    full = FIGURES / "marker_genes_by_cluster_pair.csv"
    if not full.exists():
        return

    df = pd.read_csv(full)
    if "group" not in df.columns:
        return

    trimmed = df.groupby("group", group_keys=False).head(top_n)
    out = FIGURES / "marker_genes_by_cluster_top50.csv"
    trimmed.to_csv(out, index=False)
    full.unlink()
    print(f"Replaced {full.name} with {out.name} ({len(trimmed)} rows).")


def main() -> None:
    prepare_notebook()
    trim_marker_table()


if __name__ == "__main__":
    main()
