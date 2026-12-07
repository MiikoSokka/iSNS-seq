#!/usr/bin/env python3
"""
STEP 9 - Add the Cayrou RNase A control track to the existing matrices.

Adds GSM1668882_Control_RNAseA (Cayrou et al., lifted mm9->mm10 by
../../05_scripts/02_preprocess_ref/11_liftover_mm9_to_mm10_cayrou.sh) as a
new "cayrou_RNaseA_control" column to the 1kb matrix (from
01_multiBigwigSummary_matrix.sh) and the 10kb/100kb/1Mb matrices (from
07_multiresolution_matrix.sh), WITHOUT recomputing the other 13 tracks.

Recomputing the full 1kb matrix from scratch (14 tracks, ~2.7M bins) took
~2.5h in this project; instead this script runs multiBigwigSummary on just
the one new bigwig at each resolution (~1/14th the work) and left-merges the
result into the existing matrix.rawCounts.tab files on (chrom, start, end).
matrix.npz (the deepTools-native file) is intentionally NOT updated - nothing
downstream in this pipeline reads it, only the .rawCounts.tab files are used.

After running this, delete the cached GC/bedtools-nuc files (they were
computed for the old bin set) and re-run 05 and 08 to fold the new track
into the correlation results.
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd

try:
    PROJECT_ROOT = Path(
        subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip()
    )
except subprocess.CalledProcessError:
    PROJECT_ROOT = Path.cwd()

NEW_BW = PROJECT_ROOT / "00_raw" / "ref" / "mm10" / "published" / "cayrou_liftover" / "GSM1668882_Control_RNAseA.mm10.bw"
NEW_LABEL = "cayrou_RNaseA_control"

INTDIR = PROJECT_ROOT / "02_intermediate" / "RNaseH_specificity"
MULTIRES_DIR = INTDIR / "multires"

# (raw_counts_path, bin_size)
TARGETS = [
    (INTDIR / "matrix.rawCounts.tab", 1_000),
    (MULTIRES_DIR / "matrix_10kb.rawCounts.tab", 10_000),
    (MULTIRES_DIR / "matrix_100kb.rawCounts.tab", 100_000),
    (MULTIRES_DIR / "matrix_1Mb.rawCounts.tab", 1_000_000),
]


def strip_cols(df: pd.DataFrame) -> pd.DataFrame:
    df.columns = [c.strip("#'\" ") for c in df.columns]
    return df


def main():
    if not NEW_BW.exists():
        sys.exit(f"Error: {NEW_BW} not found - run 11_liftover_mm9_to_mm10_cayrou.sh first.")

    for raw_path, binsize in TARGETS:
        if not raw_path.exists():
            sys.exit(f"Error: {raw_path} not found - run 01/07 first.")

        existing = strip_cols(pd.read_csv(raw_path, sep="\t"))
        if NEW_LABEL in existing.columns:
            print(f"[{raw_path.name}] '{NEW_LABEL}' already present - skipping.")
            continue

        print(f"[{raw_path.name}] Computing {NEW_LABEL} at binSize={binsize}...")
        tmp_npz = raw_path.with_suffix(".newtrack.npz")
        tmp_raw = raw_path.with_suffix(".newtrack.tab")
        subprocess.run(
            [
                "multiBigwigSummary", "bins",
                "--bwfiles", str(NEW_BW),
                "--labels", NEW_LABEL,
                "--binSize", str(binsize),
                "-o", str(tmp_npz),
                "--outRawCounts", str(tmp_raw),
                "--numberOfProcessors", "max",
            ],
            check=True,
        )

        new_track = strip_cols(pd.read_csv(tmp_raw, sep="\t"))
        merged = existing.merge(new_track, on=["chr", "start", "end"], how="left")
        n_missing = merged[NEW_LABEL].isna().sum()
        print(f"  Merged: {len(merged):,} rows ({n_missing:,} with no {NEW_LABEL} value)")

        merged.to_csv(raw_path, sep="\t", index=False)
        tmp_npz.unlink(missing_ok=True)
        tmp_raw.unlink(missing_ok=True)
        print(f"  Updated: {raw_path}")

    print("\n[STEP 9] Done. Next: delete cached GC/nuc files and re-run 05 and 08.")


if __name__ == "__main__":
    main()
