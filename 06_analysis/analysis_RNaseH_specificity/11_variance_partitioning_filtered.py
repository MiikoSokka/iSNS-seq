#!/usr/bin/env python3
"""
STEP 11 - Variance partitioning, repeated without cayrou_RNaseA_control,
cayrou_rep3, and pratto_ALL_rep4.

Same commonality-analysis logic as 10_variance_partitioning.py (see that
script's docstring for the method), but on a trimmed track list:
  - cayrou_RNaseA_control: a different kind of control sample, not a
    biological replicate of the origin-mapping assay.
  - cayrou_rep3: flagged throughout this analysis as a likely lower-quality
    replicate (weak correlation with rep1/rep2 in analysis_RIAN_mouse).
  - pratto_ALL_rep4: rho_vs_total ~ 0 at every bin size tested (01-08) -
    likely a low-quality/anomalous replicate, not just noisy.
cayrou_mean is recomputed here from rep1+rep2 ONLY (not rep1+2+3) so rep3's
data doesn't leak back in through the average.

This is a separate script/output rather than a modification of 10 or
_common.TRACKS, so the full-track-set results stay available for comparison
alongside this cleaned-up version. Uses its own GC/bedtools-nuc cache files
(suffixed _filtered) because excluding tracks from the dropna requirement
changes which bins qualify as "defined signal in all tracks used", so the
bin count no longer matches 05/08/10's cached nuc files.

Output: 04_figures/RNaseH_specificity/variance_partitioning_filtered.{csv,png,pdf}.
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
OUT_CSV = OUTDIR / "variance_partitioning_filtered.csv"
OUT_FIG_BASE = OUTDIR / "variance_partitioning_filtered"

EXCLUDE = {"cayrou_RNaseA_control", "cayrou_rep3", "pratto_ALL_rep4"}
FILTERED_TRACKS = [t for t in c.TRACKS if t not in EXCLUDE]

# (label, raw_matrix_path, filtered bins_bed/nuc_out cache paths, bin_size_bp)
RESOLUTIONS = [
    ("1kb", INTDIR / "matrix.rawCounts.tab",
     INTDIR / "analyzed_bins_filtered.bed", INTDIR / "analyzed_bins_filtered.nuc.tab", 1_000),
    ("10kb", MULTIRES_DIR / "matrix_10kb.rawCounts.tab",
     MULTIRES_DIR / "analyzed_bins_10kb_filtered.bed", MULTIRES_DIR / "analyzed_bins_10kb_filtered.nuc.tab", 10_000),
    ("100kb", MULTIRES_DIR / "matrix_100kb.rawCounts.tab",
     MULTIRES_DIR / "analyzed_bins_100kb_filtered.bed", MULTIRES_DIR / "analyzed_bins_100kb_filtered.nuc.tab", 100_000),
    ("1Mb", MULTIRES_DIR / "matrix_1Mb.rawCounts.tab",
     MULTIRES_DIR / "analyzed_bins_1Mb_filtered.bed", MULTIRES_DIR / "analyzed_bins_1Mb_filtered.nuc.tab", 1_000_000),
]


def main():
    print(f"Tracks included ({len(FILTERED_TRACKS)}): {FILTERED_TRACKS}")
    print(f"Tracks excluded: {sorted(EXCLUDE)}\n")

    all_rows = []

    for label, raw_matrix, bins_bed, nuc_out, binsize in RESOLUTIONS:
        if not raw_matrix.exists():
            sys.exit(f"Error: {raw_matrix} not found - run 01/07 (and 09) first.")

        print(f"[{label}] Loading matrix: {raw_matrix}")
        df = c.load_matrix(raw_matrix)
        # cayrou_mean from _common.load_matrix averages rep1+2+3; overwrite
        # with rep1+2 only so excluded rep3 doesn't leak in via the mean.
        df["cayrou_mean"] = df[["cayrou_rep1", "cayrou_rep2"]].mean(axis=1)

        df = df.dropna(subset=c.UNTREATED_COLS + [c.RNASEH_COL] + FILTERED_TRACKS).reset_index(drop=True)
        print(f"  {len(df):,} bins with defined signal across the {len(FILTERED_TRACKS)} filtered tracks")

        gc = c.get_gc_content(df, bins_bed, nuc_out)

        untreated_signal = df[c.UNTREATED_COLS].mean(axis=1)
        rnaseH_signal = df[c.RNASEH_COL]
        delta_signal = (untreated_signal - rnaseH_signal).clip(lower=0)

        for track in FILTERED_TRACKS:
            res = c.partition_variance(df[track], gc, delta_signal)
            res["dataset"] = track
            res["bin_size_label"] = label
            res["bin_size_bp"] = binsize
            all_rows.append(res)
            print(
                f"  {track:16s} R2_full={res['r2_full']:.3f}  "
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
    fig, axes = plt.subplots(1, len(bin_order), figsize=(5 * len(bin_order), 6), sharey=True)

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
    fig.suptitle(
        "Variance partitioning (filtered: no cayrou_RNaseA_control, cayrou_rep3, pratto_ALL_rep4)"
    )
    fig.tight_layout(rect=[0, 0, 0.85, 0.95])

    fig.savefig(f"{OUT_FIG_BASE}.png", dpi=200)
    fig.savefig(f"{OUT_FIG_BASE}.pdf")
    print(f"Wrote: {OUT_FIG_BASE}.png / .pdf")


if __name__ == "__main__":
    main()
