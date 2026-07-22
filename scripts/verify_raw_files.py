"""Verify that all 10x files listed in metadata.csv exist under data/raw/."""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
metadata = pd.read_csv(ROOT / "metadata.csv")

missing = []
for _, row in metadata.iterrows():
    geo = row["geo_accession"]
    sample = row["sample_id"]
    prefix = f"{geo}_{sample}_"
    for suffix in ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"):
        path = RAW / f"{prefix}{suffix}"
        if not path.exists():
            missing.append(str(path))

if missing:
    print(f"Missing {len(missing)} file(s):")
    for path in missing:
        print(path)
    raise SystemExit(1)

print(f"All {len(metadata) * 3} expected files are present in {RAW}.")
