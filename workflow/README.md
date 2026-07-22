# Snakemake workflow — GSE315510 scRNA-seq TMRE

Reproducible pipeline companion to [`analysis.ipynb`](../analysis.ipynb).

## Pipeline

```text
load_qc → integrate_harmony → stratified_de (per stratum)
```

| Rule | Output |
|------|--------|
| `load_qc` | `results/adata_qc.h5ad` |
| `integrate_harmony` | `results/adata_integrated_harmony.h5ad`, `results/figures/umap_harmony.png` |
| `stratified_de` | `results/de/{kidney_pre,kidney_post,...}.csv` |

## Quick start (kidney 4-sample subset)

```bash
cd workflow
conda install -c conda-forge -c bioconda snakemake
snakemake -j 1 --use-conda
```

Dry run:

```bash
snakemake -n
```

## Full cohort (30 libraries)

```bash
snakemake -j 1 --use-conda --configfile config/config_full.yaml
```

Requires raw files in `../data/raw/` and several GB free disk space.

## Config

- `config/config.yaml` — default kidney subset (`8418-ML-1` … `8418-ML-4`)
- `config/config_full.yaml` — all 30 libraries + 4 DE strata

Edit `sample_ids` or `de_strata` to customize.

## Next steps (portfolio)

- [ ] Add `workflow/report/` rule (Quarto or markdown summary)
- [ ] GitHub Actions: `snakemake -n` on push
- [ ] Split into its own repo and link from main project README
