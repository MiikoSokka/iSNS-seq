#!/usr/bin/env bash
set -euo pipefail

# ------------------------- Set the project root -------------------------
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------------- Set directories -------------------------
RUN_DIR=$(pwd)
PEAK_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"
OUTDIR="$PROJECT_ROOT/04_figures/eulerPlots/replicates_tSNS"
mkdir -p "$OUTDIR"

# ------------------------- Set filepaths -------------------------
tSNS1="$PEAK_DIR"/tSNS_rep1_peaks.narrowPeak
tSNS2="$PEAK_DIR"/tSNS_rep2_peaks.narrowPeak
OUTPREFIX="${OUTDIR}/euler_rep1_vs_rep2"

# ------------------------- Set logging -------------------------
SCRIPT="$0"
RUNLOG="${OUTFILE%.*}.run.log"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1


# ------------------------- Run a separate Rscript to generate plots -------------------------
Rscript "$PROJECT_ROOT/05_scripts/tools/euler_overlaps.R" \
  --setA "$tSNS1" \
  --setB "$tSNS2" \
  --labels "tSNS1,tSNS2"\
  --out-prefix "$OUTPREFIX"