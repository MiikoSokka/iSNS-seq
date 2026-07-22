#!/usr/bin/env bash
set -euo pipefail

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------
KNOWN_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"
TREATMENT_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/clusteredFORK"
OUTDIR="$PROJECT_ROOT/04_figures/sensitivity_and_recall/FORK"
mkdir -p "$OUTDIR"

# ------------------- Set tools -------------------
BATCHPLOTTER="$PROJECT_ROOT/05_scripts/tools/sn_ppv_batch.py"

# ------------------- Set filenames -------------------
KNOWNS="${KNOWN_DIR}/sacCer3_ARS_oridb_confirmed.midpoints.bed"
OUTFILE="${OUTDIR}/FORK_testing"
TREATMENT_FILES=(
  "${TREATMENT_DIR}/weightedCenters/FORK.initiation-zone.weighted-center.mean.bed"
  "${TREATMENT_DIR}/weightedCenters/FORK.initiation-zone.weighted-center.median.bed"
  "${TREATMENT_DIR}/FORK.inits.midpoints.clustered-initiationzones.midpoints.bed"
)

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="$OUTDIR"/run.log
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ------------------- Run regression and plot -------------------
python "$BATCHPLOTTER" \
  --known_file "$KNOWNS" \
  --treatment_files "${TREATMENT_FILES[@]}" \
  --extension 500 \
  --equalize_lengths False \
  --output_filename "$OUTFILE"