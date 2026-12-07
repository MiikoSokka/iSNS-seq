#!/usr/bin/env python3
"""
STEP 3 - Delta track.

delta_signal = untreated_signal - rnaseH_signal, floored at 0, per 1000bp
bin (untreated_signal = mean of the two li_RIAN Ctrl replicates, same as
02_classify_rnaseH_sensitivity.py). Exported as a bedGraph, then converted
to bigWig with UCSC bedGraphToBigWig against 00_raw/ref/mm10/genomes/mm10.chrom.sizes.

This track represents the RNase-H-sensitive fraction of RIAN-seq signal:
high delta = signal that was present untreated but lost upon RNase H
digestion (candidate bona fide RNA:DNA hybrid / R-loop signal); delta near
0 = signal unaffected by RNase H (not attributable to RNA:DNA hybrids).
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

try:
    PROJECT_ROOT = Path(
        subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip()
    )
except subprocess.CalledProcessError:
    PROJECT_ROOT = Path.cwd()

OUTDIR = PROJECT_ROOT / "02_intermediate" / "RNaseH_specificity"
RAW_MATRIX = OUTDIR / "matrix.rawCounts.tab"
CHROM_SIZES = PROJECT_ROOT / "00_raw" / "ref" / "mm10" / "genomes" / "mm10.chrom.sizes"
OUT_BEDGRAPH = OUTDIR / "delta_signal.bedgraph"
OUT_BIGWIG = OUTDIR / "delta_signal.bw"

UNTREATED_COLS = ["li_RIAN_Ctrl_rep1", "li_RIAN_Ctrl_rep2"]
RNASEH_COL = "li_RIAN_RNaseH"


def load_matrix(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df.columns = [c.strip("#'\" ") for c in df.columns]
    return df


def main():
    if not RAW_MATRIX.exists():
        sys.exit(f"Error: {RAW_MATRIX} not found - run 01_multiBigwigSummary_matrix.sh first.")
    if not CHROM_SIZES.exists():
        sys.exit(f"Error: {CHROM_SIZES} not found.")
    for tool in ("bedGraphToBigWig",):
        if subprocess.run(["which", tool], capture_output=True).returncode != 0:
            sys.exit(f"Error: required tool not found in PATH: {tool}")

    print(f"[STEP 3] Loading matrix: {RAW_MATRIX}")
    df = load_matrix(RAW_MATRIX)
    df = df.dropna(subset=UNTREATED_COLS + [RNASEH_COL]).reset_index(drop=True)
    print(f"  {len(df):,} bins with defined signal in all li_RIAN tracks")

    untreated_signal = df[UNTREATED_COLS].mean(axis=1)
    rnaseH_signal = df[RNASEH_COL]
    delta = (untreated_signal - rnaseH_signal).clip(lower=0)

    out = pd.DataFrame(
        {
            "chrom": df["chr"],
            "start": df["start"].astype(int),
            "end": df["end"].astype(int),
            "delta": delta.round(6),
        }
    )
    # Drop exact-zero bins to keep the bedGraph/bigwig compact - zero is the
    # implicit default value for uncovered bases anyway.
    out = out[out["delta"] > 0]
    out = out.sort_values(["chrom", "start"], kind="mergesort")

    OUTDIR.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT_BEDGRAPH, sep="\t", header=False, index=False)
    print(f"  Wrote bedGraph: {OUT_BEDGRAPH} ({len(out):,} nonzero bins)")

    print(f"[STEP 3] Converting to bigWig...")
    subprocess.run(
        ["bedGraphToBigWig", str(OUT_BEDGRAPH), str(CHROM_SIZES), str(OUT_BIGWIG)],
        check=True,
    )
    print(f"[STEP 3] Done. Wrote: {OUT_BIGWIG}")


if __name__ == "__main__":
    main()
