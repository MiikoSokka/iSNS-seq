#!/usr/bin/env python3
"""
STEP 2 - RNase-H sensitivity classification.

Reads the 1000bp genome-wide matrix from 01_multiBigwigSummary_matrix.sh and:
  1. Averages the li_RIAN untreated (spike-in Ctrl) replicates into one
     per-bin "untreated_signal" track.
  2. Computes a fold-change per bin: (untreated + pseudocount) / (rnaseH + pseudocount).
     Pseudocount = 1st percentile of nonzero values pooled across the
     untreated and RNaseH tracks (a single shared pseudocount, standard
     practice for ratio pseudocounts so numerator/denominator use the same
     floor).
  3. Classifies each bin as:
       sensitive  = fold_change in top quartile AND untreated_signal above
                    the genome-wide median untreated_signal
       resistant  = fold_change in bottom quartile AND untreated_signal
                    above the genome-wide median
       background = untreated_signal at or below the genome-wide median
     Bins that are above background but in the middle 50% of fold_change
     get no label and are dropped from the output (they're neither a clear
     "sensitive" nor "resistant" call).

Normalization note: no spike-in scale-factor metadata file was found
anywhere in this repo (checked 01_config/, 00_raw/ref/mm10/). The li_RIAN
bigwigs are named "Spike-in_Ctrl"/"Spike-in_RNaseH" by the original GEO
depositors, implying they are already spike-in normalized upstream of this
pipeline - no additional scaling is applied here beyond the pseudocount.

Output: rnaseH_sensitivity_classification.bed (chrom, start, end, class,
fold_change, untreated_signal), tab-separated with a '#'-commented header.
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
OUT_BED = OUTDIR / "rnaseH_sensitivity_classification.bed"

UNTREATED_COLS = ["li_RIAN_Ctrl_rep1", "li_RIAN_Ctrl_rep2"]
RNASEH_COL = "li_RIAN_RNaseH"


def load_matrix(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df.columns = [c.strip("#'\" ") for c in df.columns]
    return df


def main():
    if not RAW_MATRIX.exists():
        sys.exit(
            f"Error: {RAW_MATRIX} not found - run 01_multiBigwigSummary_matrix.sh first."
        )

    print(f"[STEP 2] Loading matrix: {RAW_MATRIX}")
    df = load_matrix(RAW_MATRIX)
    print(f"  {len(df):,} bins loaded")

    missing = [c for c in UNTREATED_COLS + [RNASEH_COL] if c not in df.columns]
    if missing:
        sys.exit(f"Error: expected columns not found in matrix: {missing}")

    # Drop bins where either the untreated mean or RNaseH signal is undefined
    # (e.g. contigs present in only some bigwigs).
    df = df.dropna(subset=UNTREATED_COLS + [RNASEH_COL]).reset_index(drop=True)
    print(f"  {len(df):,} bins with defined signal in all li_RIAN tracks")

    untreated_signal = df[UNTREATED_COLS].mean(axis=1)
    rnaseH_signal = df[RNASEH_COL]

    pooled_nonzero = pd.concat([untreated_signal, rnaseH_signal])
    pooled_nonzero = pooled_nonzero[pooled_nonzero > 0]
    pseudocount = np.percentile(pooled_nonzero, 1)
    print(f"  pseudocount (1st percentile of pooled nonzero signal) = {pseudocount:.6g}")

    fold_change = (untreated_signal + pseudocount) / (rnaseH_signal + pseudocount)

    background_threshold = untreated_signal.median()
    q75 = fold_change.quantile(0.75)
    q25 = fold_change.quantile(0.25)
    print(f"  genome-wide median untreated_signal (background threshold) = {background_threshold:.6g}")
    print(f"  fold_change quartiles: Q25={q25:.4g}  Q75={q75:.4g}")

    above_background = untreated_signal > background_threshold
    sensitive = above_background & (fold_change >= q75)
    resistant = above_background & (fold_change <= q25)
    background = ~above_background

    bin_class = pd.Series(np.nan, index=df.index, dtype=object)
    bin_class[background] = "background"
    bin_class[resistant] = "resistant"
    bin_class[sensitive] = "sensitive"  # last write wins if overlap; shouldn't overlap by construction

    out = pd.DataFrame(
        {
            "chrom": df["chr"],
            "start": df["start"].astype(int),
            "end": df["end"].astype(int),
            "class": bin_class,
            "fold_change": fold_change.round(6),
            "untreated_signal": untreated_signal.round(6),
        }
    )
    out = out.dropna(subset=["class"]).reset_index(drop=True)

    counts = out["class"].value_counts()
    print("  Classified bins:")
    for cls in ["sensitive", "resistant", "background"]:
        print(f"    {cls:12s}: {counts.get(cls, 0):,}")
    n_unclassified = len(df) - len(out)
    print(f"    (unclassified, mid-quartile above-background bins dropped: {n_unclassified:,})")

    OUTDIR.mkdir(parents=True, exist_ok=True)
    with open(OUT_BED, "w") as fh:
        fh.write("#chrom\tstart\tend\tclass\tfold_change\tuntreated_signal\n")
        out.to_csv(fh, sep="\t", header=False, index=False)

    print(f"[STEP 2] Done. Wrote: {OUT_BED}")


if __name__ == "__main__":
    main()
