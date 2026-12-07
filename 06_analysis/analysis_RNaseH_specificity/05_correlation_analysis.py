#!/usr/bin/env python3
"""
STEP 5 - Correlation analyses (primary resolution: 1000bp, matching STEP 1).

For each SNS-seq track (pratto ALL rep1-5, pratto POS/NEG rep1, cayrou mean,
cayrou rep1/rep2/rep3):
  (a) Spearman rho vs total li_RIAN untreated signal (mean of Ctrl reps).
  (b) Spearman rho vs delta_signal = max(untreated - RNaseH, 0), the
      RNase-H-sensitive fraction (same computation as 03_delta_track.py, but
      here as a plain per-bin float rather than the sparsified bedgraph).
  (c) Partial Spearman rho vs total untreated signal, controlling for GC
      content (via pingouin.partial_corr) - to check whether the raw
      correlation is just shared GC bias rather than R-loop specificity.

GC content is computed per analyzed bin with `bedtools nuc` against
00_raw/ref/mm10/genomes/mm10.fa (downloaded from UCSC into this repo for
this analysis, with the user's explicit go-ahead, since no mm10 fasta
existed here beforehand).

See also 08_multiresolution_correlation.py, which reruns this same
raw-vs-partial correlation logic at 10kb/100kb/1Mb bins to check whether the
GC-control result is stable across scales. The shared logic lives in
_common.py so both scripts stay in sync.

Output: rnaseH_specificity_correlations.csv (dataset, rho_vs_total,
p_vs_total, rho_vs_delta, p_vs_delta, partial_rho_gc, partial_p_gc).
"""
import sys
from pathlib import Path

import _common as c

INTDIR = c.PROJECT_ROOT / "02_intermediate" / "RNaseH_specificity"
RAW_MATRIX = INTDIR / "matrix.rawCounts.tab"
BINS_BED = INTDIR / "analyzed_bins.bed"
NUC_OUT = INTDIR / "analyzed_bins.nuc.tab"

OUTDIR = c.PROJECT_ROOT / "04_figures" / "RNaseH_specificity"
OUTDIR.mkdir(parents=True, exist_ok=True)
OUT_CSV = OUTDIR / "rnaseH_specificity_correlations.csv"


def main():
    if not RAW_MATRIX.exists():
        sys.exit(f"Error: {RAW_MATRIX} not found - run 01_multiBigwigSummary_matrix.sh first.")

    print("[STEP 5] Loading matrix...")
    df = c.load_matrix(RAW_MATRIX)
    df = df.dropna(subset=c.UNTREATED_COLS + [c.RNASEH_COL] + c.TRACKS).reset_index(drop=True)
    print(f"  {len(df):,} bins with defined signal across all tracks used here")

    print("[STEP 5] Computing GC content (bedtools nuc)...")
    gc = c.get_gc_content(df, BINS_BED, NUC_OUT)

    out = c.compute_correlations(df, gc)
    out.to_csv(OUT_CSV, index=False)
    print(f"[STEP 5] Done. Wrote: {OUT_CSV}")


if __name__ == "__main__":
    main()
