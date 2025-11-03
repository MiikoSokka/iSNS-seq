#!/usr/bin/env python3
"""
Join a 2-column (or multi-column) expression table (w/ columns: geneID, expressionLevel) to a BED6 file (genes) by geneID
and output a bedGraph. The expression column can be specified by index.

Example:
    ./genes_to_bedgraph.py \
        --expr expr.tsv \
        --expr-col 2 \
        --bed genes.bed \
        --bed-strip-suffix _mRNA \
        --out-bedgraph genes.expression.bedgraph
"""

import argparse
import sys
import pandas as pd
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Match gene IDs from an expression table to a BED6 and output bedGraph."
    )
    p.add_argument("--expr", required=True,
                   help="Expression table (TSV with header). Must have a geneID column (first or specify --geneid-col).")
    p.add_argument("--geneid-col", type=int, default=1,
                   help="Column number (1-based) for geneID in the expression file.")
    p.add_argument("--expr-col", type=int, required=True,
                   help="Column number (1-based) for the expression values.")
    p.add_argument("--bed", required=True,
                   help="BED6 file with geneID (or variant) in column 4.")
    p.add_argument("--out-bedgraph", required=True,
                   help="Output bedGraph file path.")
    p.add_argument("--aggregate", choices=["none", "mean", "sum", "max", "median"],
                   default="none",
                   help="Combine duplicate geneIDs in expression table.")
    p.add_argument("--fill", default="0",
                   help="Value for missing expression (use 'NA' for empty).")
    p.add_argument("--bed-strip-suffix", default="",
                   help="Strip this suffix from BED col4 (e.g., '_mRNA').")
    p.add_argument("--strip-dot-version", action="store_true",
                   help="Remove version suffixes like '.1' from both geneID sets.")
    p.add_argument("--case-insensitive", action="store_true",
                   help="Match IDs case-insensitively (lowercase).")
    return p.parse_args()


def normalize_id(series, strip_suffix, strip_dot_version, lower):
    s = series.astype(str)
    if strip_suffix:
        s = s.str.removesuffix(strip_suffix)
    if strip_dot_version:
        s = s.str.replace(r"\.\d+$", "", regex=True)
    if lower:
        s = s.str.lower()
    return s


def load_expr(path, geneid_col, expr_col, strip_dot_version, lower, aggregate):
    # pandas uses 0-based indexing; user gives 1-based
    df = pd.read_csv(path, sep="\t", dtype=str, engine="python")
    ncols = df.shape[1]
    if geneid_col > ncols or expr_col > ncols:
        sys.exit(f"ERROR: File {path} has only {ncols} columns, but you asked for col {geneid_col} or {expr_col}.")
    gene_col = df.columns[geneid_col - 1]
    val_col = df.columns[expr_col - 1]

    expr = df[[gene_col, val_col]].rename(columns={gene_col: "geneID", val_col: "expressionLevel"})
    expr["geneID"] = normalize_id(expr["geneID"], "", strip_dot_version, lower)
    expr["expressionLevel"] = pd.to_numeric(expr["expressionLevel"], errors="coerce")

    if aggregate != "none":
        func = {"mean": "mean", "sum": "sum", "max": "max", "median": "median"}[aggregate]
        expr = expr.groupby("geneID", as_index=False)["expressionLevel"].agg(func)

    return expr


def load_bed(path, strip_suffix, strip_dot_version, lower):
    bed = pd.read_csv(path, sep="\t", header=None, comment="#", engine="python",
                      names=["chrom", "start", "end", "name", "score", "strand"])
    bed["matchID"] = normalize_id(bed["name"], strip_suffix, strip_dot_version, lower)
    return bed


def main():
    args = parse_args()

    expr = load_expr(args.expr, args.geneid_col, args.expr_col,
                     args.strip_dot_version, args.case_insensitive, args.aggregate)
    bed = load_bed(args.bed, args.bed_strip_suffix, args.strip_dot_version, args.case_insensitive)

    out = bed.merge(expr, left_on="matchID", right_on="geneID", how="left")

    if args.fill.upper() == "NA":
        out["expressionLevel"] = out["expressionLevel"].astype("Float64")
        out["expressionLevel"] = out["expressionLevel"].fillna(pd.NA)
    else:
        out["expressionLevel"] = out["expressionLevel"].fillna(float(args.fill))

    bedgraph = out.loc[:, ["chrom", "start", "end", "expressionLevel"]] \
                  .sort_values(["chrom", "start"], kind="mergesort")

    Path(args.out_bedgraph).parent.mkdir(parents=True, exist_ok=True)
    bedgraph.to_csv(args.out_bedgraph, sep="\t", header=False, index=False)


if __name__ == "__main__":
    main()
