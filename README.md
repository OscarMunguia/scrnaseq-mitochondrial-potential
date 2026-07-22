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

## Limitations

- Early paired comparisons use **one TMRE-high and one TMRE-low library**; TMRE status is confounded with sample identity.
- Each kidney library in the 4-sample block has a **unique TMRE x timepoint** label.
- **Full cohort integration** (30 samples, batch correction, lung analysis) is documented as next steps in the notebook.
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
| Full 30-sample integration + batch correction | Planned |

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
| `marker_genes_by_cluster_top50.csv` | Top 50 markers per Leiden cluster |

---

## Skills demonstrated

Python · pandas · Scanpy · AnnData · QC · normalization · PCA · UMAP · Leiden clustering · differential expression · scientific writing · reproducible workflows

---

## CV one-liner (copy/paste)

> Independent reanalysis of scRNA-seq data (GSE315510): QC, clustering, and TMRE high vs low differential expression in T cells from cancer patients under immunotherapy (Scanpy/Python). https://github.com/OscarMunguia/scrnaseq-mitochondrial-potential

---

## License

MIT — see [LICENSE](LICENSE). Dataset subject to GEO terms; cite GSE315510 and the original publication when using the data.
