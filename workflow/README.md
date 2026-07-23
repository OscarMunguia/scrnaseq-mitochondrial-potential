# Snakemake workflow — GSE315510 scRNA-seq TMRE

Reproducible pipeline companion to [`analysis.ipynb`](../analysis.ipynb).

## Data on D: drive

Large files (raw 10x, cache, `.h5ad`, Snakemake outputs) live on **`D:/bioinformatics/scrnaseq-mitochondrial-potential/`** so disk **C:** stays free. Code, notebook, and `metadata.csv` stay in the git repo on OneDrive.

| Path on D: | Contents |
|------------|----------|
| `data/raw/` | 10x matrices (90 files) |
| `data/processed/` | Notebook checkpoints (`.h5ad`) |
| `cache/` | Scanpy read cache |
| `workflow/results/` | Snakemake outputs |

Edit paths in `config/config.yaml` or `config/paths_d.yaml` if your D: layout differs.

## Pipeline

```text
load_qc → integrate_harmony → stratified_de (per stratum)
```

| Rule | Output (on D:) |
|------|----------------|
| `load_qc` | `workflow/results/adata_qc.h5ad` |
| `integrate_harmony` | `adata_integrated_harmony.h5ad`, `figures/umap_harmony.png` |
| `stratified_de` | `de/{kidney_pre,kidney_post,lung_pre,lung_post}.csv` |

## Quick start (kidney 4-sample subset)

```bash
python scripts/verify_raw_files.py
cd workflow
..\.venv\Scripts\python.exe -m snakemake -n
..\.venv\Scripts\python.exe -m snakemake -j 1 --cores 1
```

## Full cohort (30 libraries)

```bash
cd workflow
..\.venv\Scripts\python.exe -m snakemake -j 1 --cores 1 --configfile config/config_full.yaml
```

Requires raw files on **D:** and ~8+ GB free on D: for checkpoints.

## Config

- `config/config.yaml` — kidney subset (4 libraries)
- `config/config_full.yaml` — all 30 libraries + 4 DE strata
- `config/paths_d.yaml` — D: path reference

## Notebook checkpoints on D:

After running the notebook, save large `.h5ad` under:

`D:/bioinformatics/scrnaseq-mitochondrial-potential/data/processed/`

Example load:

```python
import scanpy as sc
adata = sc.read_h5ad(r"D:/bioinformatics/scrnaseq-mitochondrial-potential/data/processed/adata_integrated_harmony_lite.h5ad")
```
