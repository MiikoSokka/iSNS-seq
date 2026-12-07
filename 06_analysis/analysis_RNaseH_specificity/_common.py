#!/usr/bin/env python3
"""
Shared helpers for the RNase-H specificity correlation analysis (used by
05_correlation_analysis.py at the primary 1000bp resolution, and by
08_multiresolution_correlation.py at 10kb/100kb/1Mb). Not a pipeline step
itself - has a leading underscore so it's not picked up as one of the
numbered 01-08 steps.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata
import pingouin as pg
import statsmodels.api as sm

try:
    PROJECT_ROOT = Path(
        subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip()
    )
except subprocess.CalledProcessError:
    PROJECT_ROOT = Path.cwd()

FASTA = PROJECT_ROOT / "00_raw" / "ref" / "mm10" / "genomes" / "mm10.fa"

UNTREATED_COLS = ["li_RIAN_Ctrl_rep1", "li_RIAN_Ctrl_rep2"]
RNASEH_COL = "li_RIAN_RNaseH"

TRACKS = [
    "pratto_ALL_rep1", "pratto_ALL_rep2", "pratto_ALL_rep3", "pratto_ALL_rep4", "pratto_ALL_rep5",
    "cayrou_mean", "cayrou_rep1", "cayrou_rep2", "cayrou_rep3",
    "cayrou_RNaseA_control",
]
# pratto_POS_rep1/pratto_NEG_rep1 deliberately excluded from the correlation
# analysis (05/08) - they're just a strand split of the same Rep1 ALL data,
# so including them alongside the 5 ALL replicates double-counts Rep1 and
# muddies the bin-size sweep. They're still used standalone in STEP 4's
# boxplots (which has its own separate track list).


def load_matrix(raw_matrix_path: Path) -> pd.DataFrame:
    df = pd.read_csv(raw_matrix_path, sep="\t")
    df.columns = [c.strip("#'\" ") for c in df.columns]
    df["cayrou_mean"] = df[["cayrou_rep1", "cayrou_rep2", "cayrou_rep3"]].mean(axis=1)
    return df


def get_gc_content(df: pd.DataFrame, bins_bed_path: Path, nuc_out_path: Path) -> pd.Series:
    if not FASTA.exists():
        sys.exit(f"Error: {FASTA} not found.")
    if subprocess.run(["which", "bedtools"], capture_output=True).returncode != 0:
        sys.exit("Error: bedtools not found in PATH.")

    if not nuc_out_path.exists():
        print(f"  Writing {len(df):,}-bin BED for bedtools nuc...")
        df[["chr", "start", "end"]].to_csv(bins_bed_path, sep="\t", header=False, index=False)
        print("  Running bedtools nuc...")
        with open(nuc_out_path, "w") as fh:
            subprocess.run(["bedtools", "nuc", "-fi", str(FASTA), "-bed", str(bins_bed_path)], stdout=fh, check=True)
    else:
        print(f"  Reusing existing {nuc_out_path}")

    nuc = pd.read_csv(nuc_out_path, sep="\t")
    nuc.columns = [c.lstrip("#") for c in nuc.columns]
    gc_col = [c for c in nuc.columns if "pct_gc" in c][0]
    if len(nuc) != len(df):
        sys.exit(f"Error: bedtools nuc returned {len(nuc)} rows, expected {len(df)}.")
    return nuc[gc_col].reset_index(drop=True)


def compute_correlations(df: pd.DataFrame, gc: pd.Series, tracks=None) -> pd.DataFrame:
    """df must already be dropna'd on UNTREATED_COLS + [RNASEH_COL] + tracks,
    and gc must be aligned (same row order/length) to df."""
    tracks = TRACKS if tracks is None else tracks
    untreated_signal = df[UNTREATED_COLS].mean(axis=1)
    rnaseH_signal = df[RNASEH_COL]
    delta_signal = (untreated_signal - rnaseH_signal).clip(lower=0)

    rows = []
    for track in tracks:
        sig = df[track]

        rho_total, p_total = spearmanr(sig, untreated_signal)
        rho_delta, p_delta = spearmanr(sig, delta_signal)

        pc = pg.partial_corr(
            data=pd.DataFrame({track: sig.values, "untreated": untreated_signal.values, "gc": gc.values}),
            x=track, y="untreated", covar="gc", method="spearman",
        )
        partial_rho = float(pc["r"].iloc[0])
        pval_col = "p_val" if "p_val" in pc.columns else "p-val"
        partial_p = float(pc[pval_col].iloc[0])

        rows.append(
            {
                "dataset": track,
                "rho_vs_total": rho_total,
                "p_vs_total": p_total,
                "rho_vs_delta": rho_delta,
                "p_vs_delta": p_delta,
                "partial_rho_gc_controlled": partial_rho,
                "partial_p_gc_controlled": partial_p,
            }
        )
        print(
            f"  {track:16s} rho_total={rho_total:+.3f} (p={p_total:.1e})  "
            f"rho_delta={rho_delta:+.3f} (p={p_delta:.1e})  "
            f"partial_rho(GC)={partial_rho:+.3f} (p={partial_p:.1e})"
        )

    return pd.DataFrame(rows)


def zrank(x: pd.Series) -> np.ndarray:
    """Rank-transform then z-score, so OLS coefficients are standardized betas."""
    r = rankdata(x)
    return (r - r.mean()) / r.std()


def r2_of(y: np.ndarray, X: np.ndarray) -> float:
    Xc = sm.add_constant(X)
    return sm.OLS(y, Xc).fit().rsquared


def partition_variance(track_vals: pd.Series, gc: pd.Series, delta: pd.Series) -> dict:
    """Commonality analysis (Nimon & Reio, 2006) for a 2-predictor rank
    regression: rank(track_vals) ~ rank(gc) + rank(delta)."""
    y = zrank(track_vals)
    x_gc = zrank(gc)
    x_delta = zrank(delta)

    r2_full = r2_of(y, np.column_stack([x_gc, x_delta]))
    r2_gc_only = r2_of(y, x_gc.reshape(-1, 1))
    r2_delta_only = r2_of(y, x_delta.reshape(-1, 1))

    unique_gc = r2_full - r2_delta_only
    unique_delta = r2_full - r2_gc_only
    common = r2_gc_only + r2_delta_only - r2_full

    full_fit = sm.OLS(y, sm.add_constant(np.column_stack([x_gc, x_delta]))).fit()
    beta_gc, beta_delta = full_fit.params[1], full_fit.params[2]

    gc_delta_rho = np.corrcoef(x_gc, x_delta)[0, 1]  # Pearson on ranks = Spearman
    vif = 1.0 / (1.0 - gc_delta_rho**2) if abs(gc_delta_rho) < 1 else np.inf

    return {
        "r2_full": r2_full,
        "r2_gc_only": r2_gc_only,
        "r2_delta_only": r2_delta_only,
        "unique_gc": unique_gc,
        "unique_delta": unique_delta,
        "common": common,
        "beta_gc": beta_gc,
        "beta_delta": beta_delta,
        "gc_delta_rho": gc_delta_rho,
        "vif": vif,
    }
