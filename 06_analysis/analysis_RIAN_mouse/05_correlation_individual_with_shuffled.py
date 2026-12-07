#!/usr/bin/env python3
"""
Recreates 02_correlation_individual.sh's correlation_heatmap_individual_spearman.png,
adding a shuffled (permuted-value) null version of each of the 10 real tracks,
so the heatmap shows real-vs-real, real-vs-shuffled, and shuffled-vs-shuffled
blocks side by side.

For each real track, its 10kb bin values (from the existing
02_intermediate/matrices_RIAN_mouse/individual/matrix.rawCounts.tab, reused
rather than recomputed) are randomly permuted across that track's own
covered bins (same footprint of which bins have a defined value, just a
different value-to-bin assignment - breaks any real spatial signal while
preserving the track's marginal distribution), written out as a bedGraph,
and converted to a "*_shuffled" bigwig. A single shuffle (seed=42) is used
per track, since this feeds a heatmap (one value per cell) rather than a
distribution - unlike 06_analysis/analysis_RNaseH_specificity/12's rho-vs-
bin-size null, which averages 100 draws because it's summarizing one
scalar's sampling variance rather than visualizing a matrix.

All 20 bigwigs (10 real + 10 shuffled) are then run through the exact same
deeptools multiBigwigSummary + plotCorrelation heatmap call as
02_correlation_individual.sh (binSize=10000, corMethod=spearman, skipZeros,
removeOutliers, plotNumbers, colorMap=viridis), so the result is directly
comparable to the original heatmap.

Output:
  02_intermediate/matrices_RIAN_mouse/individual_with_shuffled/shuffled_bigwigs/*_shuffled.bw
  02_intermediate/matrices_RIAN_mouse/individual_with_shuffled/matrix.{npz,rawCounts.tab}
  04_figures/correlation_RIAN_mouse/individual/correlation_heatmap_individual_spearman_with_shuffled.{png,tab}
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

try:
    PROJECT_ROOT = Path(
        subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip()
    )
except subprocess.CalledProcessError:
    PROJECT_ROOT = Path.cwd()

LI_RIAN_DIR = PROJECT_ROOT / "00_raw" / "ref" / "mm10" / "published" / "li_RIAN"
CAYROU_DIR = PROJECT_ROOT / "00_raw" / "ref" / "mm10" / "published" / "cayrou_liftover"
PRATTO_DIR = PROJECT_ROOT / "00_raw" / "ref" / "mm10" / "published" / "pratto"
CHROM_SIZES = PROJECT_ROOT / "00_raw" / "ref" / "mm10" / "genomes" / "mm10.chrom.sizes"

REAL_BW = [
    LI_RIAN_DIR / "GSM8042848_mESC_WT_rep1_pe_redup.bw",
    LI_RIAN_DIR / "GSM8042849_mESC_WT_rep2_pe_redup.bw",
    CAYROU_DIR / "GSM1668878_replicate_1.mm10.bw",
    CAYROU_DIR / "GSM1668879_replicate_2.mm10.bw",
    CAYROU_DIR / "GSM1668880_replicate_3.mm10.bw",
    PRATTO_DIR / "GSM4460454_mm10_wt_Rep1.ALL.frags.RPKM.bigwig",
    PRATTO_DIR / "GSM4460455_mm10_wt_Rep2.ALL.frags.RPKM.bigwig",
    PRATTO_DIR / "GSM4460456_mm10_wt_Rep3.ALL.frags.RPKM.bigwig",
    PRATTO_DIR / "GSM4460457_mm10_wt_Rep4.ALL.frags.RPKM.bigwig",
    PRATTO_DIR / "GSM4460458_mm10_wt_Rep5.ALL.frags.RPKM.bigwig",
]
LABELS = [
    "li_RIAN_rep1", "li_RIAN_rep2",
    "cayrou_rep1", "cayrou_rep2", "cayrou_rep3",
    "pratto_rep1", "pratto_rep2", "pratto_rep3", "pratto_rep4", "pratto_rep5",
]

BINSIZE = 10000
SEED = 42

EXISTING_RAW = PROJECT_ROOT / "02_intermediate" / "matrices_RIAN_mouse" / "individual" / "matrix.rawCounts.tab"

OUT_BASE = PROJECT_ROOT / "02_intermediate" / "matrices_RIAN_mouse" / "individual_with_shuffled"
SHUFFLED_BW_DIR = OUT_BASE / "shuffled_bigwigs"
MTX = OUT_BASE / "matrix.npz"
RAW = OUT_BASE / "matrix.rawCounts.tab"

FIG_OUTDIR = PROJECT_ROOT / "04_figures" / "correlation_RIAN_mouse" / "individual"
HEATMAP = FIG_OUTDIR / "correlation_heatmap_individual_spearman_with_shuffled.png"
CORMAT = FIG_OUTDIR / "correlation_matrix_individual_spearman_with_shuffled.tab"


def make_shuffled_bigwigs(rng: np.random.Generator):
    SHUFFLED_BW_DIR.mkdir(parents=True, exist_ok=True)
    if not EXISTING_RAW.exists():
        sys.exit(f"Error: {EXISTING_RAW} not found - run 02_correlation_individual.sh first.")

    print(f"Loading existing raw matrix: {EXISTING_RAW}")
    df = pd.read_csv(EXISTING_RAW, sep="\t")
    df.columns = [c.strip("#'\" ") for c in df.columns]

    shuffled_paths = []
    for label in LABELS:
        out_bw = SHUFFLED_BW_DIR / f"{label}_shuffled.bw"
        shuffled_paths.append(out_bw)
        if out_bw.exists():
            print(f"  Skipping {label}: {out_bw} already exists.")
            continue

        sub = df[["chr", "start", "end", label]].dropna(subset=[label]).copy()
        sub[label] = rng.permutation(sub[label].values)
        sub = sub.sort_values(["chr", "start"], kind="mergesort")

        bedgraph = SHUFFLED_BW_DIR / f"{label}_shuffled.bedgraph"
        sub.to_csv(bedgraph, sep="\t", header=False, index=False)

        print(f"  Writing {out_bw.name} ({len(sub):,} bins)...")
        subprocess.run(
            ["bedGraphToBigWig", str(bedgraph), str(CHROM_SIZES), str(out_bw)],
            check=True,
        )
        bedgraph.unlink()

    return shuffled_paths


def main():
    if not CHROM_SIZES.exists():
        sys.exit(f"Error: {CHROM_SIZES} not found.")
    for bw in REAL_BW:
        if not bw.exists():
            sys.exit(f"Error: {bw} not found.")

    rng = np.random.default_rng(SEED)
    shuffled_bw = make_shuffled_bigwigs(rng)

    all_bw = REAL_BW + shuffled_bw
    all_labels = LABELS + [f"{l}_shuffled" for l in LABELS]

    OUT_BASE.mkdir(parents=True, exist_ok=True)
    print(f"\nComputing genome-wide summary (multiBigwigSummary, binSize={BINSIZE}, {len(all_bw)} tracks)...")
    subprocess.run(
        [
            "multiBigwigSummary", "bins",
            "--bwfiles", *[str(b) for b in all_bw],
            "--labels", *all_labels,
            "--binSize", str(BINSIZE),
            "-o", str(MTX),
            "--outRawCounts", str(RAW),
            "--numberOfProcessors", "max",
        ],
        check=True,
    )

    FIG_OUTDIR.mkdir(parents=True, exist_ok=True)
    print("Plotting Spearman correlation heatmap (real + shuffled)...")
    subprocess.run(
        [
            "plotCorrelation",
            "-in", str(MTX),
            "--corMethod", "spearman",
            "--whatToPlot", "heatmap",
            "--skipZeros",
            "--removeOutliers",
            "--plotNumbers",
            "--colorMap", "viridis",
            "--outFileCorMatrix", str(CORMAT),
            "-o", str(HEATMAP),
        ],
        check=True,
    )
    print(f"\nDone. Wrote: {HEATMAP}")
    print(f"       and: {CORMAT}")


if __name__ == "__main__":
    main()
