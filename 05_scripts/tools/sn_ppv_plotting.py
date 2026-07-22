#!/usr/bin/env python3
"""
sn_ppv_plotting.py (no monkey patches)
- Deterministic color assignment matches results order
- y-axis moved to x=0 applied inline within plotting (no show/savefig patching)
"""

from __future__ import annotations

import os
from typing import Dict, Iterable, Optional, Tuple, List
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# ------------------------
# Helpers
# ------------------------
def _basename_no_ext(path: str) -> str:
    base = os.path.basename(path)
    if "." in base:
        return ".".join(base.split(".")[:-1]) or base
    return base

def _prepare_axes(figsize: Tuple[int, int] = (9, 7)) -> plt.Axes:
    fig, ax = plt.subplots(figsize=figsize)
    return ax

def _validate_df(df: pd.DataFrame) -> None:
    required = {"Total_Count", "Cumulative_Overlap_Count", "Overlap_Percentage"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"DataFrame missing required columns: {sorted(missing)}")

def load_results_from_tsv(paths: Iterable[str]) -> Dict[str, pd.DataFrame]:
    out: Dict[str, pd.DataFrame] = {}
    for p in paths:
        df = pd.read_csv(p, sep="\t")
        _validate_df(df)
        out[p] = df
    return out

def _apply_axis_at_x0(ax: plt.Axes) -> None:
    # Move y-axis to x=0 for this axes
    ax.spines['left'].set_position(('data', 0))
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    ax.yaxis.set_ticks_position('left')
    ax.xaxis.set_ticks_position('bottom')

# ------------------------
# Core plotter
# ------------------------
def plot_metric_curves(
    results: Dict[str, pd.DataFrame],
    metric_col: str,
    xlabel: str,
    ylabel: str,
    title: Optional[str] = None,
    outpath: Optional[str] = None,
    linewidth: float = 1.7,
    figsize: Tuple[int, int] = (9, 7),
    legend_ncol: int = 1,
    ylim: Optional[Tuple[float, float]] = (0, 105),
    xlim: Optional[Tuple[float, float]] = None,
    colors: Optional[List[str]] = None,
) -> plt.Axes:
    """Generic plotter for cumulative metric curves."""
    if not results:
        raise ValueError("No results provided. Expected a dict[path] -> DataFrame.")

    ax = _prepare_axes(figsize=figsize)

    # Deterministic palette
    colors_palette = colors if colors is not None else [
        '#d88171', '#885147',
        '#53d7d8', '#317e7f',
        '#cdaa4b', '#897131',
        '#cd2323',
        '#89d34e', '#598931',
        '#000000'
    ]

    # if colors is None:
    #     colors_palette = default_palette
    # elif len(colors) == 0:
    #     raise ValueError("colors list is empty; provide at least one color or omit --colors")
    # else:
    #     colors_palette = colors

    for i, (path, df) in enumerate(results.items()):
        _validate_df(df)
        label = _basename_no_ext(path)
        x = df["Total_Count"].values
        y = df[metric_col].values
        ax.plot(x, y,
                label=label,
                linewidth=linewidth,
                color=colors_palette[i % len(colors_palette)])

    ax.set_xlabel(xlabel, fontsize=16)
    ax.set_ylabel(ylabel, fontsize=16)
    if title:
        ax.set_title(title, fontsize=18, pad=10)

    if ylim is not None:
        ax.set_ylim(*ylim)
    if xlim is not None:
        ax.set_xlim(*xlim)

    # These lines control the grey horizontal lines and x axis ticks
    xmin, xmax = ax.get_xlim()
    for yline in np.arange(10, 100, 10):
        ax.axhline(y=yline, color='grey', linestyle='-', linewidth=0.5, alpha=0.5)
    ax.set_xticks(np.arange(0, xmax + 1, 250))

 
    # Legend below plot
    leg = ax.legend(
        loc='upper center',
        bbox_to_anchor=(0.5, -0.15),
        ncol=legend_ncol,
        frameon=False,
        fontsize=12
    )
    plt.tight_layout(rect=[0, 0.08, 1, 1])

    # Ensure y-axis at x=0 for all axes in this figure
    fig = ax.get_figure()
    for a in fig.get_axes():
        _apply_axis_at_x0(a)

    if outpath:
        fig.savefig(outpath, dpi=300, bbox_inches='tight')

    return ax

# ------------------------
# Public wrappers
# ------------------------
def plot_sn_curves(
    sn_results: Dict[str, pd.DataFrame],
    title: Optional[str] = "Sensitivity vs total ranked peaks",
    outpath: Optional[str] = None,
    **kwargs
) -> plt.Axes:
    """Plot sensitivity (recall): Y=Overlap_Percentage, X=Total_Count"""
    return plot_metric_curves(
        results=sn_results,
        metric_col="Overlap_Percentage",
        xlabel="Total ranked peaks",
        ylabel="Sensitivity (recall) (%)",
        title=title,
        outpath=outpath,
        **kwargs
    )

def plot_ppv_curves(
    ppv_results: Dict[str, pd.DataFrame],
    title: Optional[str] = "PPV vs total ranked peaks",
    outpath: Optional[str] = None,
    **kwargs
) -> plt.Axes:
    """Plot PPV: Y=Overlap_Percentage, X=Total_Count"""
    return plot_metric_curves(
        results=ppv_results,
        metric_col="Overlap_Percentage",
        xlabel="Total ranked peaks",
        ylabel="Positive predictive value (precision) (%)",
        title=title,
        outpath=outpath,
        **kwargs
    )

# ------------------------
# CLI
# ------------------------
def _cli():
    import argparse

    parser = argparse.ArgumentParser(description="Plot SN/PPV curves from TSVs.")
    parser.add_argument("--sn", nargs="*", default=None,
                        help="TSV files for sensitivity curves "
                             "(cols: Total_Count, Cumulative_Overlap_Count, Overlap_Percentage)")
    parser.add_argument("--ppv", nargs="*", default=None,
                        help="TSV files for PPV curves (same columns).")
    parser.add_argument("--sn-out", default=None, help="Output image path for SN plot")
    parser.add_argument("--ppv-out", default=None, help="Output image path for PPV plot")
    parser.add_argument("--figwidth", type=float, default=9.0)
    parser.add_argument("--figheight", type=float, default=7.0)
    parser.add_argument("--linewidth", type=float, default=2)
    parser.add_argument("--legend-ncol", type=int, default=1)
    parser.add_argument("--no-title", action="store_true")
    parser.add_argument("--ylim", nargs=2, type=float, default=None)
    parser.add_argument("--xlim", nargs=2, type=float, default=None)

    args = parser.parse_args()

    figsize = (args.figwidth, args.figheight)
    ylim = tuple(args.ylim) if args.ylim else (0, 100)
    xlim = tuple(args.xlim) if args.xlim else None
    title_sn = None if args.no_title else "Sensitivity vs total ranked peaks"
    title_ppv = None if args.no_title else "PPV vs total ranked peaks"

    if args.sn:
        sn = load_results_from_tsv(args.sn)
        plot_sn_curves(sn, outpath=args.sn_out, figsize=figsize, linewidth=args.linewidth,
                       legend_ncol=args.legend_ncol, ylim=ylim, xlim=xlim, title=title_sn)
        plt.close()

    if args.ppv:
        ppv = load_results_from_tsv(args.ppv)
        plot_ppv_curves(ppv, outpath=args.ppv_out, figsize=figsize, linewidth=args.linewidth,
                        legend_ncol=args.legend_ncol, ylim=ylim, xlim=xlim, title=title_ppv)
        plt.close()

    if not (args.sn or args.ppv):
        parser.error("Provide at least one of --sn or --ppv with TSV files.")

if __name__ == "__main__":
    _cli()
