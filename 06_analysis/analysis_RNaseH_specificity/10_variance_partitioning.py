#!/usr/bin/env python3
"""
STEP 10 - Variance partitioning: relative contribution of GC content vs.
RNase-H-sensitive (R-loop) signal to each SNS-seq track.

The correlation analysis in 05/08 tests GC and R-loop-sensitivity one at a
time (partial correlation controls for GC only when asking about the total
signal, and never puts GC and delta_signal in the same model). This script
instead fits, for every SNS-seq track at every bin size, a joint two-predictor
model:

    rank(SNS_signal) ~ rank(GC) + rank(delta_signal)

and decomposes R² via commonality analysis (Nimon & Reio, 2006):
    unique_GC    = R2(GC,delta) - R2(delta only)   - variance only GC explains
    unique_delta = R2(GC,delta) - R2(GC only)       - variance only delta explains
    common       = R2(GC only) + R2(delta only) - R2(GC,delta)  - variance
                   either could explain (confounded/shared; can be slightly
                   negative if there's a suppression effect - that's a valid,
                   if unusual, result of commonality analysis, not a bug)

Variables are rank-transformed (not log1p) before fitting, for two reasons:
(1) consistency with the Spearman-based correlations used everywhere else in
this pipeline (chosen because genomic signal is right-skewed); (2) as a
built-in sanity check, since with a single predictor this rank-OLS R² is
just that predictor's Spearman rho squared, directly comparable to 05/08's
rho_vs_total/rho_vs_delta values.

Also reports the variance inflation factor (VIF) for the two predictors
(equal for both in a 2-predictor model) via their Spearman correlation, to
flag when GC and delta_signal are collinear enough that the split becomes
unstable - this is common at coarse bin sizes (isochore-scale GC domains
also happen to be the scale where this whole analysis shows the biggest raw
correlations, so some collinearity here is expected).

Reuses the bedtools-nuc GC caches already written by 05/08 - no new GC
computation needed unless those caches don't exist yet (run 05 and 08 first).

Output:
  - variance_partitioning.csv: one row per (dataset, bin_size).
  - variance_partitioning.{png,pdf}: one panel per bin size, stacked bars
    (unique_GC / common / unique_delta) per dataset.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import _common as c

INTDIR = c.PROJECT_ROOT / "02_intermediate" / "RNaseH_specificity"
MULTIRES_DIR = INTDIR / "multires"
OUTDIR = c.PROJECT_ROOT / "04_figures" / "RNaseH_specificity"
OUTDIR.mkdir(parents=True, exist_ok=True)
OUT_CSV = OUTDIR / "variance_partitioning.csv"
OUT_FIG_BASE = OUTDIR / "variance_partitioning"

# (label, raw_matrix_path, bins_bed_path, nuc_out_path, bin_size_bp)
RESOLUTIONS = [
    ("1kb", INTDIR / "matrix.rawCounts.tab",
     INTDIR / "analyzed_bins.bed", INTDIR / "analyzed_bins.nuc.tab", 1_000),
    ("10kb", MULTIRES_DIR / "matrix_10kb.rawCounts.tab",
     MULTIRES_DIR / "analyzed_bins_10kb.bed", MULTIRES_DIR / "analyzed_bins_10kb.nuc.tab", 10_000),
    ("100kb", MULTIRES_DIR / "matrix_100kb.rawCounts.tab",
     MULTIRES_DIR / "analyzed_bins_100kb.bed", MULTIRES_DIR / "analyzed_bins_100kb.nuc.tab", 100_000),
    ("1Mb", MULTIRES_DIR / "matrix_1Mb.rawCounts.tab",
     MULTIRES_DIR / "analyzed_bins_1Mb.bed", MULTIRES_DIR / "analyzed_bins_1Mb.nuc.tab", 1_000_000),
]


def main():
    all_rows = []

    for label, raw_matrix, bins_bed, nuc_out, binsize in RESOLUTIONS:
        if not raw_matrix.exists():
            sys.exit(f"Error: {raw_matrix} not found - run 01/07 (and 09) first.")

        print(f"[{label}] Loading matrix: {raw_matrix}")
        df = c.load_matrix(raw_matrix)
        df = df.dropna(subset=c.UNTREATED_COLS + [c.RNASEH_COL] + c.TRACKS).reset_index(drop=True)
        print(f"  {len(df):,} bins with defined signal across all tracks used here")

        if not nuc_out.exists():
            sys.exit(
                f"Error: {nuc_out} not found - run 05_correlation_analysis.py (for 1kb) or "
                f"08_multiresolution_correlation.py (for 10kb/100kb/1Mb) first to build the GC cache."
            )
        gc = c.get_gc_content(df, bins_bed, nuc_out)

        untreated_signal = df[c.UNTREATED_COLS].mean(axis=1)
        rnaseH_signal = df[c.RNASEH_COL]
        delta_signal = (untreated_signal - rnaseH_signal).clip(lower=0)

        for track in c.TRACKS:
            res = c.partition_variance(df[track], gc, delta_signal)
            res["dataset"] = track
            res["bin_size_label"] = label
            res["bin_size_bp"] = binsize
            all_rows.append(res)
            print(
                f"  {track:22s} R2_full={res['r2_full']:.3f}  "
                f"unique_GC={res['unique_gc']:+.3f}  unique_delta={res['unique_delta']:+.3f}  "
                f"common={res['common']:+.3f}  VIF={res['vif']:.2f}"
            )

    combined = pd.DataFrame(all_rows)[
        ["dataset", "bin_size_label", "bin_size_bp", "r2_full", "r2_gc_only", "r2_delta_only",
         "unique_gc", "unique_delta", "common", "beta_gc", "beta_delta", "gc_delta_rho", "vif"]
    ]
    combined.to_csv(OUT_CSV, index=False)
    print(f"\nDone. Wrote: {OUT_CSV}")

    # --- Plot: one panel per bin size, stacked bars per dataset ---
    bin_order = [r[0] for r in RESOLUTIONS]
    datasets = list(dict.fromkeys(combined["dataset"]))
    fig, axes = plt.subplots(1, len(bin_order), figsize=(5.5 * len(bin_order), 6), sharey=True)

    for ax, label in zip(axes, bin_order):
        sub = combined[combined["bin_size_label"] == label].set_index("dataset").loc[datasets]
        x = np.arange(len(datasets))
        ax.bar(x, sub["unique_gc"], label="unique to GC", color="#1f77b4")
        ax.bar(x, sub["common"], bottom=sub["unique_gc"], label="shared (GC & R-loop)", color="#7f7f7f")
        ax.bar(
            x, sub["unique_delta"],
            bottom=sub["unique_gc"] + sub["common"],
            label="unique to R-loop-sensitive signal", color="#d62728",
        )
        ax.axhline(0, color="k", lw=0.6)
        ax.set_xticks(x)
        ax.set_xticklabels(datasets, rotation=60, ha="right", fontsize=8)
        ax.set_title(f"bin size = {label}", fontsize=10)
        ax.set_ylim(-0.1, 1.0)

    axes[0].set_ylabel("R² (variance of rank(SNS signal) explained)")
    axes[-1].legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.02, 1.0))
    fig.suptitle("Variance partitioning: GC content vs. RNase-H-sensitive signal")
    fig.tight_layout(rect=[0, 0, 0.85, 0.95])

    fig.savefig(f"{OUT_FIG_BASE}.png", dpi=200)
    fig.savefig(f"{OUT_FIG_BASE}.pdf")
    print(f"Wrote: {OUT_FIG_BASE}.png / .pdf")


if __name__ == "__main__":
    main()
