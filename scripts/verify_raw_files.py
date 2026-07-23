"""Verify that all 10x files listed in metadata.csv exist under data/raw/."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RAW = Path("D:/bioinformatics/scrnaseq-mitochondrial-potential/data/raw")
FALLBACK_RAW = ROOT / "data" / "raw"


def verify(raw_dir: Path, metadata_path: Path) -> bool:
    if not raw_dir.is_dir():
        print(f"FAIL: raw directory not found: {raw_dir}")
        return False

    metadata = pd.read_csv(metadata_path)
    missing = []
    for _, row in metadata.iterrows():
        prefix = f"{row['geo_accession']}_{row['sample_id']}_"
        for suffix in ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"):
            path = raw_dir / f"{prefix}{suffix}"
            if not path.exists():
                missing.append(str(path))

    if missing:
        print(f"Missing {len(missing)} file(s) in {raw_dir}:")
        for path in missing[:10]:
            print(f"  {path}")
        if len(missing) > 10:
            print(f"  ... and {len(missing) - 10} more")
        return False

    print(f"OK: all {len(metadata) * 3} expected files in {raw_dir}")
    return True


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=None,
        help=f"10x raw folder (default: {DEFAULT_RAW}, else project data/raw)",
    )
    parser.add_argument(
        "--metadata",
        type=Path,
        default=ROOT / "metadata.csv",
    )
    args = parser.parse_args()

    raw = args.raw_dir
    if raw is None:
        raw = DEFAULT_RAW if DEFAULT_RAW.is_dir() else FALLBACK_RAW

    sys.exit(0 if verify(raw, args.metadata) else 1)


if __name__ == "__main__":
    main()
