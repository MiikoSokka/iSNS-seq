#!/usr/bin/env python3
"""
STEP 8 (follow-up to 05) - Correlation at coarser bin sizes.

Reruns the same raw-vs-partial (GC-controlled) Spearman correlation logic as
05_correlation_analysis.py (see _common.py), at 10kb/100kb/1Mb bins (from
07_multiresolution_matrix.sh) plus the original 1000bp result (from 05, read
straight from its existing CSV rather than recomputed), to check whether the
GC-control result is a fine-resolution artifact or holds across scales.

Output:
  - rnaseH_specificity_correlations_multires.csv: one row per
    (dataset, bin_size), all four resolutions combined.
  - rnaseH_specificity_correlations_multires.{png,pdf}: rho_vs_total,
    rho_vs_delta, and partial_rho_gc_controlled vs bin size, one line per
    dataset, log-scaled x-axis.
"""
import sys
from pathlib import Path

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import _common as c

MULTIRES_DIR = c.PROJECT_ROOT / "02_intermediate" / "RNaseH_specificity" / "multires"
PRIMARY_CSV = c.PROJECT_ROOT / "04_figures" / "RNaseH_specificity" / "rnaseH_specificity_correlations.csv"

OUTDIR = c.PROJECT_ROOT / "04_figures" / "RNaseH_specificity"
OUTDIR.mkdir(parents=True, exist_ok=True)
OUT_CSV = OUTDIR / "rnaseH_specificity_correlations_multires.csv"
OUT_FIG_BASE = OUTDIR / "rnaseH_specificity_correlations_multires"

# (label, bin size in bp, used for x-axis ordering/plotting)
RESOLUTIONS = [("1kb", 1_000), ("10kb", 10_000), ("100kb", 100_000), ("1Mb", 1_000_000)]


def correlations_at(label: str) -> pd.DataFrame:
    raw_matrix = MULTIRES_DIR / f"matrix_{label}.rawCounts.tab"
    bins_bed = MULTIRES_DIR / f"analyzed_bins_{label}.bed"
    nuc_out = MULTIRES_DIR / f"analyzed_bins_{label}.nuc.tab"

    if not raw_matrix.exists():
        sys.exit(f"Error: {raw_matrix} not found - run 07_multiresolution_matrix.sh first.")

    print(f"[{label}] Loading matrix: {raw_matrix}")
    df = c.load_matrix(raw_matrix)
    df = df.dropna(subset=c.UNTREATED_COLS + [c.RNASEH_COL] + c.TRACKS).reset_index(drop=True)
    print(f"  {len(df):,} bins with defined signal across all tracks used here")

    print(f"[{label}] Computing GC content (bedtools nuc)...")
    gc = c.get_gc_content(df, bins_bed, nuc_out)

    out = c.compute_correlations(df, gc)
    out.insert(0, "bin_size_label", label)
    return out


def main():
    all_rows = []

    if PRIMARY_CSV.exists():
        print(f"[1kb] Reusing existing result: {PRIMARY_CSV}")
        primary = pd.read_csv(PRIMARY_CSV)
        primary.insert(0, "bin_size_label", "1kb")
        all_rows.append(primary)
    else:
        print("[1kb] No existing rnaseH_specificity_correlations.csv found - run 05_correlation_analysis.py first.")

    for label, _ in RESOLUTIONS[1:]:
        all_rows.append(correlations_at(label))

    combined = pd.concat(all_rows, ignore_index=True)
    bin_size_map = dict(RESOLUTIONS)
    combined["bin_size_bp"] = combined["bin_size_label"].map(bin_size_map)
    combined.to_csv(OUT_CSV, index=False)
    print(f"\nDone. Wrote: {OUT_CSV}")

    # Comparison plot: one panel per metric, one line per dataset, x=bin size (log)
    metrics = [
        ("rho_vs_total", "Spearman rho vs total untreated signal"),
        ("rho_vs_delta", "Spearman rho vs delta (RNaseH-sensitive) signal"),
        ("partial_rho_gc_controlled", "Partial Spearman rho vs total, GC-controlled"),
    ]
    datasets = combined["dataset"].unique()
    fig, axes = plt.subplots(1, len(metrics), figsize=(6 * len(metrics), 5), sharex=True)

    for ax, (col, title) in zip(axes, metrics):
        for ds in datasets:
            sub = combined[combined["dataset"] == ds].sort_values("bin_size_bp")
            ax.plot(sub["bin_size_bp"], sub[col], marker="o", label=ds, alpha=0.8)
        ax.set_xscale("log")
        ax.set_ylim(0, 1)
        ax.axhline(0, color="k", lw=0.5, ls="--")
        ax.set_xlabel("bin size (bp)")
        ax.set_ylabel("Spearman rho")
        ax.set_title(title, fontsize=10)

    axes[-1].legend(fontsize=7, loc="center left", bbox_to_anchor=(1.02, 0.5))
    fig.suptitle("Raw and GC-partialled correlation vs bin size (1kb - 1Mb)")
    fig.tight_layout(rect=[0, 0, 0.85, 0.95])

    fig.savefig(f"{OUT_FIG_BASE}.png", dpi=200)
    fig.savefig(f"{OUT_FIG_BASE}.pdf")
    print(f"Wrote: {OUT_FIG_BASE}.png / .pdf")


if __name__ == "__main__":
    main()
