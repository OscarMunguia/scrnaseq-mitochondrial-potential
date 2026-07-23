# Single-cell RNA-seq: mitochondrial potential (TMRE) in T cells

[![Python](https://img.shields.io/badge/Python-3.10+-blue.svg)](https://www.python.org/)
[![Scanpy](https://img.shields.io/badge/Scanpy-1.12+-green.svg)](https://scanpy.readthedocs.io/)

Exploratory **single-cell RNA-seq** analysis of PBMC T cells sorted by **TMRE** (mitochondrial membrane potential) from kidney and lung cancer patients before and after **immune checkpoint inhibitor** treatment.

**Data:** [GSE315510](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315510) (30 libraries, metadata in `metadata.csv`).

![Kidney cohort UMAP](figures/kidney_umap_overview.png)

*Kidney subset (4 libraries, ~12k cells after QC): UMAP colored by Leiden cluster, TMRE status, treatment timepoint, and sample.*

---

## Key findings (exploratory)

- TMRE **high** cells show higher expression of **naive/memory T cell** genes (`IL7R`, `SELL`, `CCR7`, `LEF1`, `LTB`) in Wilcoxon tests after excluding ribosomal and mitochondrial genes.
- Leiden clustering on a paired TMRE high/low subset identifies interpretable T cell states (naive/memory, cytotoxic, activation, and a small non-T cluster).
- **Kidney 4-sample** block reproduces similar TMRE-high markers (`CD52`, `SELL`, `S100A4`, `ITGB1`, `LEF1`).
- **Full cohort** (30 libraries, ~121k cells after QC): Harmony batch correction by `sample_id` separates kidney and lung on UMAP; stratified TMRE DE shows more TMRE-high cells in kidney strata and more TMRE-low cells in lung strata (exploratory).

## Limitations

- Early paired comparisons use **one TMRE-high and one TMRE-low library**; TMRE status is confounded with sample identity.
- Each kidney library in the 4-sample block has a **unique TMRE x timepoint** label.
- Two kidney libraries are labeled **Mixed-timepoint** and were excluded from pre/post stratified DE.
- Full-cohort checkpoints (`.h5ad`) are local only; see notebook for Harmony integration details.
- This repo is an **independent reanalysis** of public data, not a reproduction of the original publication's full pipeline.

---

## Quick start

```bash
python -m venv .venv
.venv\Scripts\activate          # Windows
pip install -r requirements.txt
```

1. Download raw 10x files — see [docs/DOWNLOAD_DATA.md](docs/DOWNLOAD_DATA.md).
2. Verify files: `python scripts/verify_raw_files.py`
3. Open and run [`analysis.ipynb`](analysis.ipynb) from the project root.

Optional reproducible kidney pipeline (no notebook UI):

```bash
python scripts/run_kidney_pipeline.py
```
### Snakemake workflow (reproducible)

```bash
cd workflow
..\.venv\Scripts\python.exe -m snakemake -n
..\.venv\Scripts\python.exe -m snakemake -j 1 --cores 1
```

Full cohort (30 libraries):

```bash
cd workflow
..\.venv\Scripts\python.exe -m snakemake -j 1 --cores 1 --configfile config/config_full.yaml
```

Large data and `.h5ad` checkpoints live on **D:** — see [workflow/README.md](workflow/README.md).

---

## Repository layout

```text
analysis.ipynb              # Main analysis notebook
metadata.csv                # Curated sample annotations (30 libraries)
requirements.txt
docs/DOWNLOAD_DATA.md       # How to obtain GSE315510 matrices
scripts/
  verify_raw_files.py       # Check data/raw completeness
  run_kidney_pipeline.py    # Kidney subset end-to-end script
  workflow/                   # Snakemake pipeline (workflow/README.md)
figures/                    # Exported plots and marker-gene tables
data/raw/                   # 10x files (local only, gitignored)
data/processed/             # AnnData checkpoints (gitignored)
```

---

## Analysis workflow

| Step | Status |
|------|--------|
| Metadata load and raw file verification | Done |
| Single-library QC, normalization, PCA, UMAP | Done |
| Paired TMRE low/high (2 samples): clustering and DE | Done (exploratory) |
| Kidney 4-sample subset: QC, embedding, TMRE DE | Done (exploratory) |
| Full 30-sample integration + Harmony batch correction | Done (exploratory) |
| Stratified TMRE DE (kidney/lung × pre/post) | Done (exploratory) |
| Snakemake workflow (4-sample + full cohort) | Done |

---

## Main outputs (`figures/`)

| File | Description |
|------|-------------|
| `kidney_umap_overview.png` | UMAP for kidney 4-sample subset |
| `kidney_qc_by_sample.png` | QC metrics per kidney library |
| `umap_leiden_tmre_pair.png` | Paired subset UMAP |
| `tmre_high_low_dotplot.png` | Selected TMRE-associated genes |
| `kidney_tmre_high_vs_low_marker_genes_filtered.csv` | Kidney TMRE DE (ribo/MT excluded) |
| `kidney_post_vs_pre_marker_genes_filtered.csv` | Kidney post vs pre treatment |
| `tmre_high_vs_low_marker_genes_filtered.csv` | Paired subset TMRE DE |
| `kidney_pre_tmre_high_vs_low.csv` | Full cohort: kidney pre-treatment TMRE DE |
| `kidney_post_tmre_high_vs_low.csv` | Full cohort: kidney post-treatment TMRE DE |
| `lung_pre_tmre_high_vs_low.csv` | Full cohort: lung pre-treatment TMRE DE |
| `lung_post_tmre_high_vs_low.csv` | Full cohort: lung post-treatment TMRE DE |
| `marker_genes_by_cluster_top50.csv` | Top 50 markers per Leiden cluster |

---

## Skills demonstrated

Python · pandas · Scanpy · AnnData · QC · normalization · PCA · UMAP · Harmony batch correction · Leiden clustering · differential expression · scientific writing · reproducible workflows

---

## CV one-liner (copy/paste)

> Independent reanalysis of scRNA-seq data (GSE315510): 30-sample Harmony integration, clustering, and stratified TMRE high vs low differential expression in T cells from kidney/lung cancer patients under immunotherapy (Scanpy/Python). https://github.com/OscarMunguia/scrnaseq-mitochondrial-potential

---

## License

MIT — see [LICENSE](LICENSE). Dataset subject to GEO terms; cite GSE315510 and the original publication when using the data.
