#!/usr/bin/env bash
set -euo pipefail

# Averages the 2 ENCODE ES-E14 total RNA-seq replicates (fetched by
# ../01_fetch_ref/04_fetch_encode_totalRNA_mESC.sh) into 4 signal-resolution
# (50bp) bigwigs for IGV viewing: unique/all reads x plus/minus strand.
#
# ENCODE's own minus-strand bigwigs store POSITIVE values (verified by
# inspection - not already negative), so the minus-strand averages here are
# negated (bigwigAverage --scaleFactors=-1 per input) to render below the
# zero line in IGV, matching the stranded-coverage display convention
# already used elsewhere in this project (see
# 06_analysis/analysis_RIAN_mouse/04_generate_signal_tracks.sh's pratto
# NEG track).

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

SRC_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/encode_totalRNA_mESC"
OUTDIR="$PROJECT_ROOT/02_intermediate/bigwig_averages_totalRNA_mESC"
mkdir -p "$OUTDIR"

BINSIZE=50

command -v bigwigAverage >/dev/null 2>&1 || {
  echo "Error: bigwigAverage not found in PATH (part of deeptools)." >&2
  exit 1
}

RUN_FILE="$0"
RUNLOG="$OUTDIR/average.run.log"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

average_pair() {
  local desc="$1" rep1="$2" rep2="$3" out="$4" negate="$5"
  if [[ -s "$out" ]]; then
    echo "Skipping: $out already exists."
    return
  fi
  echo "[$(date)] Averaging $desc..."
  local note="binSize=${BINSIZE}, bigwigAverage mean of $desc"
  if [[ "$negate" == "yes" ]]; then
    bigwigAverage -b "$rep1" "$rep2" --scaleFactors=-1:-1 --binSize "$BINSIZE" -p max -o "$out"
    note="$note (negated for IGV display)"
  else
    bigwigAverage -b "$rep1" "$rep2" --binSize "$BINSIZE" -p max -o "$out"
  fi
  log_figure "$out" "$RUN_FILE" "$note"
}

average_pair "unique-reads plus strand" \
  "$SRC_DIR/ENCFF968GGL_rep1_unique_plus.bigWig" "$SRC_DIR/ENCFF907JEV_rep2_unique_plus.bigWig" \
  "$OUTDIR/totalRNA_unique_plus_mean.bw" no

average_pair "unique-reads minus strand" \
  "$SRC_DIR/ENCFF282TOX_rep1_unique_minus.bigWig" "$SRC_DIR/ENCFF373ZMQ_rep2_unique_minus.bigWig" \
  "$OUTDIR/totalRNA_unique_minus_mean.bw" yes

average_pair "all-reads plus strand" \
  "$SRC_DIR/ENCFF566AAM_rep1_all_plus.bigWig" "$SRC_DIR/ENCFF082OYG_rep2_all_plus.bigWig" \
  "$OUTDIR/totalRNA_all_plus_mean.bw" no

average_pair "all-reads minus strand" \
  "$SRC_DIR/ENCFF214DQB_rep1_all_minus.bigWig" "$SRC_DIR/ENCFF659ODI_rep2_all_minus.bigWig" \
  "$OUTDIR/totalRNA_all_minus_mean.bw" yes

echo "[$(date)] Done. Signal-resolution averaged bigwigs in: $OUTDIR"
