# Downloading GSE315510 raw data

This project uses the public GEO series [GSE315510](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315510).

Raw 10x Genomics matrices are **not** stored in git. Download them locally into `data/raw/`.

## Expected file naming

Each of the 30 libraries in `metadata.csv` needs three files:

```text
data/raw/{geo_accession}_{sample_id}_barcodes.tsv.gz
data/raw/{geo_accession}_{sample_id}_features.tsv.gz
data/raw/{geo_accession}_{sample_id}_matrix.mtx.gz
```

Example:

```text
data/raw/GSM9429755_8418-ML-1_barcodes.tsv.gz
data/raw/GSM9429755_8418-ML-1_features.tsv.gz
data/raw/GSM9429755_8418-ML-1_matrix.mtx.gz
```

## Option 1: GEO web interface

1. Open [GSE315510](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315510).
2. Scroll to **Supplementary file** or individual **GSM** sample pages.
3. Download matrix files for each sample.
4. Rename files to match the pattern above (see `metadata.csv` for `geo_accession` and `sample_id`).

## Option 2: GEO FTP (advanced)

GEO FTP paths follow the standard layout:

```text
ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315510/supplementary/
```

Use the GSM accession from `metadata.csv` to locate each sample's matrix files on the GSM page if filenames differ after download.

## Verify downloads

From the project root, run:

```bash
python scripts/verify_raw_files.py
```

Or open `analysis.ipynb` and run the **Verify Raw 10x Files** section.

## Citation

When using this dataset, cite the original GSE315510 publication and GEO accession. This repository is an independent exploratory reanalysis workflow.
