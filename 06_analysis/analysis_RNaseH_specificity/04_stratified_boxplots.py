#!/usr/bin/env python3
"""
STEP 4 - Stratified signal comparison (boxplots).

For each SNS-seq track (pratto ALL rep1-5, pratto POS/NEG rep1, cayrou mean,
and cayrou rep1/rep2/rep3 individually), extracts per-bin signal at the
sensitive / resistant / background bins from STEP 2, plus a chromosome-
matched random "shuffled" control, and plots log2-scaled boxplots with
Mann-Whitney U p-values for sensitive-vs-resistant and sensitive-vs-shuffled.

Shuffled control: rather than continuously shuffling coordinates (which
would land off the fixed 1000bp grid and require re-querying the bigwigs),
we resample bins directly from the STEP 1 matrix - for each chromosome, we
draw as many random bins from that chromosome's full pool of matrix bins as
there are classified (sensitive+resistant+background) bins on that
chromosome. This gives the same bin count, the same bin size (1000bp, same
grid as everything else here), and the same per-chromosome composition as
the real classified set, without needing off-grid signal lookups.

cayrou_rep3 QC flag: in the earlier correlation analysis (analysis_RIAN_mouse),
cayrou_rep3 correlated only 0.30-0.55 with rep1/rep2, well below rep1-vs-rep2
(0.64) - it's plotted here but flagged as a likely lower-quality replicate.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    PROJECT_ROOT = Path(
        subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip()
    )
except subprocess.CalledProcessError:
    PROJECT_ROOT = Path.cwd()

INTDIR = PROJECT_ROOT / "02_intermediate" / "RNaseH_specificity"
RAW_MATRIX = INTDIR / "matrix.rawCounts.tab"
CLASS_BED = INTDIR / "rnaseH_sensitivity_classification.bed"

OUTDIR = PROJECT_ROOT / "04_figures" / "RNaseH_specificity"
OUTDIR.mkdir(parents=True, exist_ok=True)
OUT_STATS_CSV = INTDIR / "step4_group_stats.csv"
OUT_FIG_BASE = OUTDIR / "stratified_signal_boxplots"

SEED = 42
GROUP_ORDER = ["sensitive", "resistant", "background", "shuffled"]
GROUP_COLORS = {"sensitive": "#d62728", "resistant": "#1f77b4", "background": "#7f7f7f", "shuffled": "#2ca02c"}

# (column_in_matrix_or_None_if_derived, display_label, flag_note)
TRACKS = [
    ("pratto_ALL_rep1", "pratto_ALL_rep1", None),
    ("pratto_ALL_rep2", "pratto_ALL_rep2", None),
    ("pratto_ALL_rep3", "pratto_ALL_rep3", None),
    ("pratto_ALL_rep4", "pratto_ALL_rep4", None),
    ("pratto_ALL_rep5", "pratto_ALL_rep5", None),
    ("pratto_POS_rep1", "pratto_POS_rep1", None),
    ("pratto_NEG_rep1", "pratto_NEG_rep1", None),
    ("cayrou_mean", "cayrou_mean", None),
    ("cayrou_rep1", "cayrou_rep1", None),
    ("cayrou_rep2", "cayrou_rep2", None),
    ("cayrou_rep3", "cayrou_rep3", "QC: weak vs rep1/rep2 (r=0.30-0.55)"),
]


def load_matrix() -> pd.DataFrame:
    df = pd.read_csv(RAW_MATRIX, sep="\t")
    df.columns = [c.strip("#'\" ") for c in df.columns]
    df["cayrou_mean"] = df[["cayrou_rep1", "cayrou_rep2", "cayrou_rep3"]].mean(axis=1)
    return df


def load_classification() -> pd.DataFrame:
    return pd.read_csv(CLASS_BED, sep="\t", comment=None, header=0,
                        names=["chrom", "start", "end", "class", "fold_change", "untreated_signal"],
                        skiprows=1)


def build_shuffled_control(matrix: pd.DataFrame, classified: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    picks = []
    for chrom, n in classified.groupby("chrom").size().items():
        pool = matrix.index[matrix["chr"] == chrom]
        if len(pool) == 0:
            continue
        n_draw = min(n, len(pool))
        picks.append(rng.choice(pool, size=n_draw, replace=False))
    idx = np.concatenate(picks) if picks else np.array([], dtype=int)
    out = matrix.loc[idx, ["chr", "start", "end"]].rename(columns={"chr": "chrom"}).copy()
    out["class"] = "shuffled"
    return out.reset_index(drop=True)


def pseudocount_for(series: pd.Series) -> float:
    nz = series[series > 0]
    if len(nz) == 0:
        return 1e-6
    return max(np.percentile(nz, 1), 1e-6)


def annotate_pvalue(ax, x1, x2, y, p):
    label = f"p={p:.2e}" if p >= 1e-300 else "p<1e-300"
    ax.plot([x1, x1, x2, x2], [y, y * 1.03, y * 1.03, y], lw=1, c="k")
    ax.text((x1 + x2) / 2, y * 1.04, label, ha="center", va="bottom", fontsize=7)


def main():
    if not RAW_MATRIX.exists():
        sys.exit(f"Error: {RAW_MATRIX} not found - run 01_multiBigwigSummary_matrix.sh first.")
    if not CLASS_BED.exists():
        sys.exit(f"Error: {CLASS_BED} not found - run 02_classify_rnaseH_sensitivity.py first.")

    print("[STEP 4] Loading matrix and classification...")
    matrix = load_matrix()
    classified = load_classification()
    print(f"  matrix bins: {len(matrix):,}  classified bins: {len(classified):,}")

    rng = np.random.default_rng(SEED)
    shuffled = build_shuffled_control(matrix, classified, rng)
    print(f"  shuffled control bins: {len(shuffled):,}")

    bins_by_group = pd.concat(
        [classified[["chrom", "start", "end", "class"]], shuffled[["chrom", "start", "end", "class"]]],
        ignore_index=True,
    )

    merged = bins_by_group.merge(
        matrix, left_on=["chrom", "start", "end"], right_on=["chr", "start", "end"], how="left"
    )
    missing = merged[TRACKS[0][0]].isna().sum() if TRACKS else 0
    if missing:
        print(f"  WARNING: {missing} group bins had no matching row in the matrix (dropped).")
    merged = merged.dropna(subset=[t[0] for t in TRACKS])

    n_tracks = len(TRACKS)
    ncols = 3
    nrows = int(np.ceil(n_tracks / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(5 * ncols, 4.5 * nrows), squeeze=False)

    stats_rows = []

    for i, (col, label, flag) in enumerate(TRACKS):
        ax = axes[i // ncols][i % ncols]
        pc = pseudocount_for(merged[col])
        log2sig = np.log2(merged[col] + pc)

        data = []
        for g in GROUP_ORDER:
            vals = log2sig[merged["class"] == g].values
            data.append(vals)
            stats_rows.append(
                {
                    "track": label,
                    "group": g,
                    "n": len(vals),
                    "median_log2_signal": float(np.median(vals)) if len(vals) else np.nan,
                    "median_signal": float(np.median(merged.loc[merged["class"] == g, col])) if len(vals) else np.nan,
                }
            )

        bp = ax.boxplot(data, labels=GROUP_ORDER, showfliers=False, patch_artist=True)
        for patch, g in zip(bp["boxes"], GROUP_ORDER):
            patch.set_facecolor(GROUP_COLORS[g])
            patch.set_alpha(0.6)

        # Mann-Whitney U: sensitive vs resistant, sensitive vs shuffled
        sens = log2sig[merged["class"] == "sensitive"].values
        resi = log2sig[merged["class"] == "resistant"].values
        shuf = log2sig[merged["class"] == "shuffled"].values
        ymax = max((np.percentile(v, 95) for v in data if len(v)), default=1)
        yrange = ymax - min((np.percentile(v, 5) for v in data if len(v)), default=0)
        yrange = yrange if yrange > 0 else 1

        p_sr = p_ss = np.nan
        if len(sens) > 0 and len(resi) > 0:
            _, p_sr = mannwhitneyu(sens, resi, alternative="two-sided")
            annotate_pvalue(ax, 1, 2, ymax + 0.06 * yrange, p_sr)
        if len(sens) > 0 and len(shuf) > 0:
            _, p_ss = mannwhitneyu(sens, shuf, alternative="two-sided")
            annotate_pvalue(ax, 1, 4, ymax + 0.16 * yrange, p_ss)

        for row in stats_rows[-4:]:
            if row["track"] == label and row["group"] == "sensitive":
                row["mwu_p_sensitive_vs_resistant"] = p_sr
                row["mwu_p_sensitive_vs_shuffled"] = p_ss

        title = label + (f"\n[{flag}]" if flag else "")
        ax.set_title(title, fontsize=9)
        ax.set_ylabel("log2(signal + pseudocount)")
        ax.tick_params(axis="x", labelrotation=30)

    for j in range(n_tracks, nrows * ncols):
        axes[j // ncols][j % ncols].axis("off")

    fig.suptitle(
        "SNS-seq signal stratified by RNase-H sensitivity class (RIAN-seq spike-in Ctrl vs RNaseH)",
        fontsize=12,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.97])

    fig.savefig(f"{OUT_FIG_BASE}.png", dpi=200)
    fig.savefig(f"{OUT_FIG_BASE}.pdf")
    print(f"[STEP 4] Wrote: {OUT_FIG_BASE}.png / .pdf")

    stats_df = pd.DataFrame(stats_rows)
    stats_df.to_csv(OUT_STATS_CSV, index=False)
    print(f"[STEP 4] Wrote: {OUT_STATS_CSV}")


if __name__ == "__main__":
    main()
