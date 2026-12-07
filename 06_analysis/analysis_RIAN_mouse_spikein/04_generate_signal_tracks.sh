#!/usr/bin/env bash
set -euo pipefail

# Generates replicate-averaged SIGNAL bigwigs (native-ish resolution, for
# genome-browser viewing) - distinct from the coarse 10kb-binned averages in
# 02_intermediate/bigwig_averages_RIAN_mouse_spikein/*_mean.mm10.bw, which
# exist only as input to the correlation analysis (01-03) and are too blocky
# to inspect real signal shape.
#
# RNaseH is not averaged (see ../analysis_RIAN_mouse_spikein/README.txt) -
# its raw bigwig (00_raw/ref/mm10/published/li_RIAN/GSM8042852_..._RNASEH_pe_redup.bw)
# is already single-sample and needs no averaging for browsing.
#
# Uses deeptools bigwigAverage (binSize=50bp default, gaps treated as 0),
# which averages bigwigs directly rather than via genome-wide fixed-bin
# summary + reconstruction, so it preserves much more of the original
# signal's spatial detail than ../../05_scripts/tools/average_bigwigs.sh.

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

LI_RIAN_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/li_RIAN"
CAYROU_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/cayrou_liftover"
PRATTO_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/pratto"
OUTDIR="$PROJECT_ROOT/02_intermediate/bigwig_averages_RIAN_mouse_spikein"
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

echo "[$(date)] Averaging li_RIAN spike-in Ctrl signal (Ctrl rep1, Ctrl rep2)..."
LI_RIAN_OUT="$OUTDIR/li_RIAN_spikein_Ctrl_mean.signal.bw"
if [[ -s "$LI_RIAN_OUT" ]]; then
  echo "Skipping: $LI_RIAN_OUT already exists."
else
  bigwigAverage \
    -b "$LI_RIAN_DIR/GSM8042850_mESC_Spike-in_Ctrl_rep1_pe_redup.bw" \
       "$LI_RIAN_DIR/GSM8042851_mESC_Spike-in_Ctrl_rep2_pe_redup.bw" \
    --binSize "$BINSIZE" \
    -p max \
    -o "$LI_RIAN_OUT"
  log_figure "$LI_RIAN_OUT" "$RUN_FILE" "binSize=${BINSIZE}, bigwigAverage mean of Spike-in_Ctrl_rep1/rep2 (RNaseH excluded - not a Ctrl replicate)"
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

echo "[$(date)] Done. Signal-resolution averaged bigwigs in: $OUTDIR"
