#!/usr/bin/env bash
set -euo pipefail

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------
KNOWN_DIR="$PROJECT_ROOT/06_analysis/analysis_efficiency_hawkins_smith/hawkins_timecourse/efficiency_quartiles"
TREATMENT_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/clusteredFORK"
SNS_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.5"
ORC_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/ORC/04-control-k1-q001"
OK_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/OK_02_OEM_summits"
FORK_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/clusteredFORK/weightedCenters"
OUTDIR="$PROJECT_ROOT/04_figures/sensitivity_and_recall/comparisons_highEfficientORIs"
mkdir -p "$OUTDIR"

# ------------------- Set tools -------------------
BATCHPLOTTER="$PROJECT_ROOT/05_scripts/tools/sn_ppv_batch.py"

# ------------------- Set filenames -------------------
Q3="$KNOWN_DIR"/sacCer3_ARS_oridb_confirmed_efficiency_Q3.midpoints.bed
Q4="$KNOWN_DIR"/sacCer3_ARS_oridb_confirmed_efficiency_Q4.midpoints.bed
cat "$Q3" "$Q4" | sort -k1,1 -k2,2n > temp
KNOWNS=temp
OUTFILE="${OUTDIR}/FORK_testing"
TREATMENT_FILES=(
  "${SNS_DIR}/tSNS_rep1_summits.bed"
  "${SNS_DIR}/tSNS_rep2_summits.bed"
  "${SNS_DIR}/iSNS_rep1_summits.bed"
  "${SNS_DIR}/iSNS_rep2_summits.bed"
  "${ORC_DIR}/belsky-2015-orc-async-rep1-enhancedlocal_seed10468_summits.bed.gz"
  "${ORC_DIR}/belsky-2015-orc-async-rep2-enhancedlocal_seed10468_summits.bed.gz"
  "${FORK_DIR}/FORK.initiation-zone.weighted-center.median.bed"
  "${OK_DIR}/whitehouse-2013-okseq-wt-yeast-rep1-very-sensitive-local-pe-q2-fragcov-swOEM.ranksorted.bed"
  "${OK_DIR}/whitehouse-2013-okseq-wt-yeast-rep2-very-sensitive-local-pe-q2-fragcov-swOEM.ranksorted.bed"
  "${SNS_DIR}/tSNS_rep1_summits.shuffled.bed"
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

  rm temp