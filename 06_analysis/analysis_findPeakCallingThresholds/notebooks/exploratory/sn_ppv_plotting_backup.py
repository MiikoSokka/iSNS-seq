
"""
sn_ppv_plotting.py
------------------
Plotting utilities for sensitivity (SN) and positive predictive value (PPV)
curves produced from overlap analyses. Designed to work with inputs shaped like:

sn_results = {
    "path/to/sample1.bed": pd.DataFrame(
        columns=["Total_Count","Cumulative_Overlap_Count","Overlap_Percentage"]
    ),
    ...
}

ppv_results = { ... }  # same schema

Key features
- Uses matplotlib only (no seaborn), suitable for headless scripts.
- Labels use just the basename of each path (no directories).
- Legend placed below the plot; thicker spines; readable fonts.
- Optional file saving.
"""

from __future__ import annotations

import os
from typing import Dict, Iterable, Optional, Tuple
import pandas as pd
import matplotlib.pyplot as plt


REQUIRED_COLS = ["Total_Count", "Cumulative_Overlap_Count", "Overlap_Percentage"]


def _basename_no_ext(path: str) -> str:
    base = os.path.basename(path)
    root, _ = os.path.splitext(base)
    return root


def _validate_df(df: pd.DataFrame) -> None:
    missing = [c for c in REQUIRED_COLS if c not in df.columns]
    if missing:
        raise ValueError(f"DataFrame missing required columns: {missing}")


def _prepare_axes(figsize: Tuple[int, int] = (9, 7)) -> plt.Axes:
    fig = plt.figure(figsize=figsize)
    ax = fig.add_subplot(111)
    # Aesthetics
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_linewidth(2)
    ax.spines['bottom'].set_linewidth(2)
    ax.tick_params(axis='both', which='major', labelsize=14, length=6, width=1.5)
    return ax


def _final_percentage(df: pd.DataFrame) -> float:
    """Return the last Overlap_Percentage (useful for table/legend)."""
    _validate_df(df)
    if len(df) == 0:
        return float('nan')
    return float(df["Overlap_Percentage"].iloc[-1])


def plot_metric_curves(
    results: Dict[str, pd.DataFrame],
    metric_col: str,
    xlabel: str,
    ylabel: str,
    title: Optional[str] = None,
    outpath: Optional[str] = None,
    linewidth: float = 2,
    figsize: Tuple[int, int] = (9, 7),
    legend_ncol: int = 1,
    ylim: Optional[Tuple[float, float]] = (0, 100),
    xlim: Optional[Tuple[float, float]] = None,
) -> plt.Axes:
    """
    Generic plotter for cumulative metric curves.

    Parameters
    ----------
    results : dict[str, DataFrame]
        Mapping of file path -> DataFrame with REQUIRED_COLS present.
    metric_col : str
        Column name to plot on Y (e.g., 'Overlap_Percentage').
    xlabel, ylabel : str
        Axis labels.
    title : str, optional
        Title shown at the top.
    outpath : str, optional
        If provided, saves the figure there (format inferred from extension).
    linewidth : float
        Line width for each curve.
    figsize : (w, h)
        Figure size in inches.
    legend_ncol : int
        Number of columns for legend layout.
    ylim, xlim : tuple, optional
        Axis limits.

    Returns
    -------
    matplotlib.axes.Axes
    """
    # Validate inputs
    if not results:
        raise ValueError("No results provided. Expected a dict[path] -> DataFrame.")

    ax = _prepare_axes(figsize=figsize)

    for path, df in results.items():
        _validate_df(df)
        label = _basename_no_ext(path)
        x = df["Total_Count"].values
        y = df[metric_col].values
        ax.plot(x, y, label=label, linewidth=linewidth)

    ax.set_xlabel(xlabel, fontsize=16)
    ax.set_ylabel(ylabel, fontsize=16)
    if title:
        ax.set_title(title, fontsize=18, pad=10)

    if ylim is not None:
        ax.set_ylim(*ylim)
    if xlim is not None:
        ax.set_xlim(*xlim)

    # Legend below plot
    leg = ax.legend(
        loc='upper center',
        bbox_to_anchor=(0.5, -0.15),
        ncol=legend_ncol,
        frameon=False,
        fontsize=12
    )
    plt.tight_layout(rect=[0, 0.08, 1, 1])

    if outpath:
        plt.savefig(outpath, dpi=300, bbox_inches='tight')

    return ax


def plot_sn_curves(
    sn_results: Dict[str, pd.DataFrame],
    title: Optional[str] = "Sensitivity vs total ranked peaks",
    outpath: Optional[str] = None,
    **kwargs
) -> plt.Axes:
    """
    Plot sensitivity (a.k.a. recall) curves:
    Y = Overlap_Percentage, X = Total_Count
    """
    return plot_metric_curves(
        results=sn_results,
        metric_col="Overlap_Percentage",
        xlabel="Total ranked peaks",
        ylabel="Sensitivity (% overlapped)",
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
    """
    Plot PPV (precision) curves:
    Y = Overlap_Percentage, X = Total_Count
    """
    return plot_metric_curves(
        results=ppv_results,
        metric_col="Overlap_Percentage",
        xlabel="Total ranked peaks",
        ylabel="PPV (% of top-N that overlap)",
        title=title,
        outpath=outpath,
        **kwargs
    )


def summarize_final_percentages(results: Dict[str, pd.DataFrame]) -> pd.DataFrame:
    """
    Build a small summary table with the last Overlap_Percentage for each series.
    Returns DataFrame with columns: [label, final_overlap_percentage].
    """
    rows = []
    for path, df in results.items():
        rows.append({
            "label": _basename_no_ext(path),
            "final_overlap_percentage": _final_percentage(df)
        })
    return pd.DataFrame(rows).sort_values("label").reset_index(drop=True)


def load_results_from_tsv(paths: Iterable[str]) -> Dict[str, pd.DataFrame]:
    """
    Convenience loader if your data are saved as TSVs with REQUIRED_COLS.
    The key in the dict is the provided path.
    """
    out = {}
    for p in paths:
        df = pd.read_csv(p, sep='\t')
        _validate_df(df)
        out[p] = df
    return out


# If used as a script, provide a simple CLI that plots SN and/or PPV from TSVs.
def _cli():
    import argparse

    parser = argparse.ArgumentParser(description="Plot SN/PPV curves from TSVs.")
    parser.add_argument("--sn", nargs="*", default=None,
                        help="TSV files for sensitivity curves (columns: Total_Count, Cumulative_Overlap_Count, Overlap_Percentage)")
    parser.add_argument("--ppv", nargs="*", default=None,
                        help="TSV files for PPV curves (same columns).")
    parser.add_argument("--sn-out", default=None, help="Output image path for SN plot (e.g., sn.tiff or sn.png).")
    parser.add_argument("--ppv-out", default=None, help="Output image path for PPV plot.")
    parser.add_argument("--figwidth", type=float, default=9.0)
    parser.add_argument("--figheight", type=float, default=7.0)
    parser.add_argument("--linewidth", type=float, default=2.5)
    parser.add_argument("--legend-ncol", type=int, default=1)
    parser.add_argument("--no-ylim", action="store_true", help="Do not force Y to [0,100].")

    args = parser.parse_args()

    ylim = None if args.no_ylim else (0, 100)
    figsize = (args.figwidth, args.figheight)

    if args.sn:
        sn = load_results_from_tsv(args.sn)
        plot_sn_curves(sn, outpath=args.sn_out, figsize=figsize, linewidth=args.linewidth, legend_ncol=args.legend_ncol, ylim=ylim)
        plt.close()

    if args.ppv:
        ppv = load_results_from_tsv(args.ppv)
        plot_ppv_curves(ppv, outpath=args.ppv_out, figsize=figsize, linewidth=args.linewidth, legend_ncol=args.legend_ncol, ylim=ylim)
        plt.close()

    if not (args.sn or args.ppv):
        parser.error("Provide at least one of --sn or --ppv with TSV files.")


if __name__ == "__main__":
    _cli()
