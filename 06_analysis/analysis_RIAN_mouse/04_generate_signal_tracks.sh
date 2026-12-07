#!/usr/bin/env bash
set -euo pipefail

# Generates replicate-averaged SIGNAL bigwigs (native-ish resolution, for
# genome-browser viewing) - distinct from the coarse 10kb-binned averages in
# 02_intermediate/bigwig_averages_RIAN_mouse/{li_RIAN,cayrou,pratto}_mean.mm10.bw,
# which exist only as input to the correlation analysis (01-03) and are too
# blocky to inspect real signal shape.
#
# Also generates strand-split pratto POS/NEG averages (5 replicates each);
# the NEG one is negated so IGV renders it below the zero line, the standard
# stranded-coverage display convention.
#
# Uses deeptools bigwigAverage (binSize=50bp default, gaps treated as 0),
# which averages bigwigs directly rather than via genome-wide fixed-bin
# summary + reconstruction, so it preserves much more of the original
# signal's spatial detail than ../../05_scripts/tools/average_bigwigs.sh.

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

LI_RIAN_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/li_RIAN"
CAYROU_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/cayrou_liftover"
PRATTO_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/pratto"
OUTDIR="$PROJECT_ROOT/02_intermediate/bigwig_averages_RIAN_mouse"
mkdir -p "$OUTDIR"

BINSIZE=50

command -v bigwigAverage >/dev/null 2>&1 || {
  echo "Error: bigwigAverage not found in PATH (part of deeptools)." >&2
  exit 1
}

RUN_FILE="$0"
RUNLOG="$OUTDIR/generate_signal_tracks.run.log"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

echo "[$(date)] Averaging li_RIAN signal (WT rep1, rep2)..."
LI_RIAN_OUT="$OUTDIR/li_RIAN_mean.signal.bw"
if [[ -s "$LI_RIAN_OUT" ]]; then
  echo "Skipping: $LI_RIAN_OUT already exists."
else
  bigwigAverage \
    -b "$LI_RIAN_DIR/GSM8042848_mESC_WT_rep1_pe_redup.bw" \
       "$LI_RIAN_DIR/GSM8042849_mESC_WT_rep2_pe_redup.bw" \
    --binSize "$BINSIZE" \
    -p max \
    -o "$LI_RIAN_OUT"
  log_figure "$LI_RIAN_OUT" "$RUN_FILE" "binSize=${BINSIZE}, bigwigAverage mean of WT rep1/rep2"
fi

echo "[$(date)] Averaging cayrou_liftover signal (replicate 1, 2, 3)..."
CAYROU_OUT="$OUTDIR/cayrou_mean.signal.bw"
if [[ -s "$CAYROU_OUT" ]]; then
  echo "Skipping: $CAYROU_OUT already exists."
else
  bigwigAverage \
    -b "$CAYROU_DIR/GSM1668878_replicate_1.mm10.bw" \
       "$CAYROU_DIR/GSM1668879_replicate_2.mm10.bw" \
       "$CAYROU_DIR/GSM1668880_replicate_3.mm10.bw" \
    --binSize "$BINSIZE" \
    -p max \
    -o "$CAYROU_OUT"
  log_figure "$CAYROU_OUT" "$RUN_FILE" "binSize=${BINSIZE}, bigwigAverage mean of replicate_1/2/3"
fi

echo "[$(date)] Averaging pratto signal (ALL.frags.RPKM rep1..rep5)..."
PRATTO_OUT="$OUTDIR/pratto_mean.signal.bw"
if [[ -s "$PRATTO_OUT" ]]; then
  echo "Skipping: $PRATTO_OUT already exists."
else
  bigwigAverage \
    -b "$PRATTO_DIR/GSM4460454_mm10_wt_Rep1.ALL.frags.RPKM.bigwig" \
       "$PRATTO_DIR/GSM4460455_mm10_wt_Rep2.ALL.frags.RPKM.bigwig" \
       "$PRATTO_DIR/GSM4460456_mm10_wt_Rep3.ALL.frags.RPKM.bigwig" \
       "$PRATTO_DIR/GSM4460457_mm10_wt_Rep4.ALL.frags.RPKM.bigwig" \
       "$PRATTO_DIR/GSM4460458_mm10_wt_Rep5.ALL.frags.RPKM.bigwig" \
    --binSize "$BINSIZE" \
    -p max \
    -o "$PRATTO_OUT"
  log_figure "$PRATTO_OUT" "$RUN_FILE" "binSize=${BINSIZE}, bigwigAverage mean of 5 pratto ALL.frags.RPKM replicates"
fi

echo "[$(date)] Averaging pratto POS strand signal (POS.frags.RPKM rep1..rep5)..."
PRATTO_POS_OUT="$OUTDIR/pratto_POS_mean.signal.bw"
if [[ -s "$PRATTO_POS_OUT" ]]; then
  echo "Skipping: $PRATTO_POS_OUT already exists."
else
  bigwigAverage \
    -b "$PRATTO_DIR/GSM4460454_mm10_wt_Rep1.POS.frags.RPKM.bigwig" \
       "$PRATTO_DIR/GSM4460455_mm10_wt_Rep2.POS.frags.RPKM.bigwig" \
       "$PRATTO_DIR/GSM4460456_mm10_wt_Rep3.POS.frags.RPKM.bigwig" \
       "$PRATTO_DIR/GSM4460457_mm10_wt_Rep4.POS.frags.RPKM.bigwig" \
       "$PRATTO_DIR/GSM4460458_mm10_wt_Rep5.POS.frags.RPKM.bigwig" \
    --binSize "$BINSIZE" \
    -p max \
    -o "$PRATTO_POS_OUT"
  log_figure "$PRATTO_POS_OUT" "$RUN_FILE" "binSize=${BINSIZE}, bigwigAverage mean of 5 pratto POS.frags.RPKM replicates"
fi

echo "[$(date)] Averaging pratto NEG strand signal (NEG.frags.RPKM rep1..rep5), negated for IGV display..."
PRATTO_NEG_OUT="$OUTDIR/pratto_NEG_mean.signal.bw"
if [[ -s "$PRATTO_NEG_OUT" ]]; then
  echo "Skipping: $PRATTO_NEG_OUT already exists."
else
  # --scaleFactors multiplies each input by -1 before averaging, which is
  # equivalent to negating the plain average (verified: identical magnitude,
  # opposite sign) - so the negative strand renders below the zero line in
  # IGV, the standard stranded-coverage convention.
  bigwigAverage \
    -b "$PRATTO_DIR/GSM4460454_mm10_wt_Rep1.NEG.frags.RPKM.bigwig" \
       "$PRATTO_DIR/GSM4460455_mm10_wt_Rep2.NEG.frags.RPKM.bigwig" \
       "$PRATTO_DIR/GSM4460456_mm10_wt_Rep3.NEG.frags.RPKM.bigwig" \
       "$PRATTO_DIR/GSM4460457_mm10_wt_Rep4.NEG.frags.RPKM.bigwig" \
       "$PRATTO_DIR/GSM4460458_mm10_wt_Rep5.NEG.frags.RPKM.bigwig" \
    --scaleFactors=-1:-1:-1:-1:-1 \
    --binSize "$BINSIZE" \
    -p max \
    -o "$PRATTO_NEG_OUT"
  log_figure "$PRATTO_NEG_OUT" "$RUN_FILE" "binSize=${BINSIZE}, bigwigAverage mean of 5 pratto NEG.frags.RPKM replicates, negated (scaleFactors=-1 each) so IGV renders it below zero"
fi

echo "[$(date)] Done. Signal-resolution averaged bigwigs in: $OUTDIR"
