#!/usr/bin/env python3
"""
STEP 12 - Spearman rho vs total signal, with a permutation-shuffled null,
for the individual SNS-seq replicates (based on 08's
rnaseH_specificity_correlations_multires.pdf, restricted to just the "rho vs
total" metric).

Tracks: pratto_ALL_rep1-5 and cayrou_rep1-3 (8 individual replicates).
cayrou_mean and cayrou_RNaseA_control are excluded per request - this is a
per-replicate diagnostic, not a summary-track comparison.

"Total RIAN-seq signal" here = mean of the plain WT replicates (GSM8042848,
GSM8042849) - NOT the spike-in Ctrl replicates (GSM8042850/GSM8042851) used
by every other script in this folder (01-11). This is the only step in the
analysis_RNaseH_specificity pipeline that doesn't touch RNase H/delta signal
at all (it only plots rho vs total), so it's the one place where swapping in
the plain WT series is meaningful and doesn't disrupt anything else - the
rest of the pipeline needs the spike-in Ctrl/RNaseH pairing specifically
because that's what makes "RNase-H-sensitive fraction" well-defined. WT
signal isn't part of any existing RNaseH_specificity matrix (it was never
needed there), so it's fetched here directly via a small per-resolution
multiBigwigSummary call (2 files only - fast) and cached under
02_intermediate/RNaseH_specificity/wt_untreated/.
The previous version of this figure (using spike-in Ctrl) is archived as
rho_vs_total_with_shuffled_spikein_ctrl.{csv,png,pdf} in the output dir.

Null model: for each track, at each bin size independently, the track's bin
values are randomly permuted (values reassigned to random bins, breaking any
real spatial relationship with RIAN-seq signal while exactly preserving the
track's own marginal distribution) and Spearman rho vs total untreated
signal is recomputed. This is repeated N_PERM=100 times per track per bin
size (not just once) - at the coarsest resolution (1Mb, ~2,700 bins) a
single shuffle can show non-trivial spurious correlation by chance, so the
null is reported as mean +/- SD across draws rather than one noisy point.
Implementation note: Spearman rho is Pearson correlation of ranks, so ranks
are computed once per track and then permuted directly (O(N) per draw)
rather than re-ranking on every permutation - this is what makes N_PERM=100
tractable at ~1.2M bins.

Bin set here = bins with defined signal in both WT replicates and the 8
SNS-seq tracks (dropna'd fresh against WT, not reusing 08's spike-in-based
dropna, since WT has no relationship to the spike-in/RNaseH bin-availability
criteria).

Output:
  - rho_vs_total_with_shuffled.csv: dataset, bin_size, real_rho,
    null_rho_mean, null_rho_std, n_perm.
  - rho_vs_total_with_shuffled.{png,pdf}: one line per track (solid = real,
    dashed = shuffled null mean, shaded = null +/- SD), log-scaled x-axis.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import _common as c

INTDIR = c.PROJECT_ROOT / "02_intermediate" / "RNaseH_specificity"
MULTIRES_DIR = INTDIR / "multires"
WT_DIR = INTDIR / "wt_untreated"
OUTDIR = c.PROJECT_ROOT / "04_figures" / "RNaseH_specificity"
OUTDIR.mkdir(parents=True, exist_ok=True)
OUT_CSV = OUTDIR / "rho_vs_total_with_shuffled.csv"
OUT_FIG_BASE = OUTDIR / "rho_vs_total_with_shuffled"

EXCLUDE = {"cayrou_mean", "cayrou_RNaseA_control"}
FILTERED_TRACKS = [t for t in c.TRACKS if t not in EXCLUDE]

SEED = 42
N_PERM = 100

LI_RIAN_DIR = c.PROJECT_ROOT / "00_raw" / "ref" / "mm10" / "published" / "li_RIAN"
WT_BW = [
    LI_RIAN_DIR / "GSM8042848_mESC_WT_rep1_pe_redup.bw",
    LI_RIAN_DIR / "GSM8042849_mESC_WT_rep2_pe_redup.bw",
]
WT_COLS = ["li_RIAN_WT_rep1", "li_RIAN_WT_rep2"]

RESOLUTIONS = [
    ("1kb", INTDIR / "matrix.rawCounts.tab", 1_000),
    ("10kb", MULTIRES_DIR / "matrix_10kb.rawCounts.tab", 10_000),
    ("100kb", MULTIRES_DIR / "matrix_100kb.rawCounts.tab", 100_000),
    ("1Mb", MULTIRES_DIR / "matrix_1Mb.rawCounts.tab", 1_000_000),
]


def load_wt_signal(label: str, binsize: int) -> pd.DataFrame:
    """Returns a (chr, start, end, li_RIAN_WT_rep1, li_RIAN_WT_rep2) table,
    computing+caching it if not already present."""
    WT_DIR.mkdir(parents=True, exist_ok=True)
    raw_path = WT_DIR / f"wt_{label}.rawCounts.tab"
    if not raw_path.exists():
        npz_path = WT_DIR / f"wt_{label}.npz"
        print(f"  Computing WT rep1/rep2 signal at {label} (binSize={binsize})...")
        subprocess.run(
            [
                "multiBigwigSummary", "bins",
                "--bwfiles", *[str(b) for b in WT_BW],
                "--labels", *WT_COLS,
                "--binSize", str(binsize),
                "-o", str(npz_path),
                "--outRawCounts", str(raw_path),
                "--numberOfProcessors", "max",
            ],
            check=True,
        )
    wt = pd.read_csv(raw_path, sep="\t")
    wt.columns = [c_.strip("#'\" ") for c_ in wt.columns]
    return wt


def main():
    print(f"Tracks included ({len(FILTERED_TRACKS)}): {FILTERED_TRACKS}")
    print(f"Tracks excluded: {sorted(EXCLUDE)}\n")

    rng = np.random.default_rng(SEED)
    rows = []

    for label, raw_matrix, binsize in RESOLUTIONS:
        if not raw_matrix.exists():
            sys.exit(f"Error: {raw_matrix} not found - run 01/07 (and 09) first.")

        print(f"[{label}] Loading SNS-seq matrix: {raw_matrix}")
        df = c.load_matrix(raw_matrix)
        df = df.dropna(subset=FILTERED_TRACKS).reset_index(drop=True)

        wt = load_wt_signal(label, binsize)
        df = df.merge(wt, on=["chr", "start", "end"], how="inner")
        df = df.dropna(subset=WT_COLS).reset_index(drop=True)
        print(f"  {len(df):,} bins with defined signal in WT rep1/rep2 and all 8 SNS-seq tracks")

        untreated_signal = df[WT_COLS].mean(axis=1)
        rank_untreated = rankdata(untreated_signal)

        for track in FILTERED_TRACKS:
            rank_track = rankdata(df[track])
            real_rho = np.corrcoef(rank_track, rank_untreated)[0, 1]

            null_rhos = np.empty(N_PERM)
            for i in range(N_PERM):
                shuffled = rng.permutation(rank_track)
                null_rhos[i] = np.corrcoef(shuffled, rank_untreated)[0, 1]

            rows.append(
                {
                    "dataset": track,
                    "bin_size_label": label,
                    "bin_size_bp": binsize,
                    "real_rho": real_rho,
                    "null_rho_mean": null_rhos.mean(),
                    "null_rho_std": null_rhos.std(),
                    "n_perm": N_PERM,
                }
            )
            print(
                f"  {track:16s} real_rho={real_rho:+.3f}  "
                f"null_rho={null_rhos.mean():+.4f} +/- {null_rhos.std():.4f} (n={N_PERM})"
            )

    combined = pd.DataFrame(rows)
    combined.to_csv(OUT_CSV, index=False)
    print(f"\nDone. Wrote: {OUT_CSV}")

    # --- Plot ---
    bin_order = [r[0] for r in RESOLUTIONS]
    bin_bp = dict((r[0], r[2]) for r in RESOLUTIONS)
    datasets = list(dict.fromkeys(combined["dataset"]))
    colors = plt.cm.tab10(np.linspace(0, 1, len(datasets)))

    fig, ax = plt.subplots(figsize=(9, 7))
    for ds, color in zip(datasets, colors):
        sub = combined[combined["dataset"] == ds].copy()
        sub["x"] = sub["bin_size_label"].map(bin_bp)
        sub = sub.sort_values("x")

        ax.plot(sub["x"], sub["real_rho"], marker="o", color=color, label=ds, lw=1.8)
        ax.plot(sub["x"], sub["null_rho_mean"], marker="x", color=color, ls="--", lw=1, alpha=0.7)
        ax.fill_between(
            sub["x"],
            sub["null_rho_mean"] - sub["null_rho_std"],
            sub["null_rho_mean"] + sub["null_rho_std"],
            color=color, alpha=0.15,
        )

    ax.set_xscale("log")
    ax.set_ylim(-0.1, 1.0)
    ax.axhline(0, color="k", lw=0.5, ls=":")
    ax.set_xlabel("bin size (bp)")
    ax.set_ylabel("Spearman rho vs total WT RIAN-seq signal")
    ax.set_title(
        "Real (solid) vs shuffled-null (dashed, mean±SD of 100 permutations) correlation"
    )
    ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.02, 1.0))
    fig.tight_layout(rect=[0, 0, 0.82, 1])

    fig.savefig(f"{OUT_FIG_BASE}.png", dpi=200)
    fig.savefig(f"{OUT_FIG_BASE}.pdf")
    print(f"Wrote: {OUT_FIG_BASE}.png / .pdf")


if __name__ == "__main__":
    main()
