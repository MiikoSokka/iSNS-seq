#!/usr/bin/env bash
set -euo pipefail

# Set the project root
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# Set directory paths
RUN_DIR=$(pwd)
BW_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"
ORI_DIR="$PROJECT_ROOT/06_analysis/analysis_efficiency_hawkins_smith/hawkins_timecourse/efficiency_quartiles"
ORI2_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"
MTX_DIR="$PROJECT_ROOT/02_intermediate/matrices_SNSoverORI_efficiencyQuartiles/hawkins_timecourse"
mkdir -p "$MTX_DIR"
OUTDIR="$PROJECT_ROOT/04_figures/heatmap_SNSoverORI_efficiencyQuartiles/hawkins_timecourse"
mkdir -p "$OUTDIR"

# Set variables
LENGTH=5000

# Set file paths
RUN_FILE="${RUN_DIR}/generate_heatmaps_referencepoint.sh"
RFILE1="$ORI_DIR"/sacCer3_ARS_oridb_confirmed_efficiency_Q1.midpoints.bed
RFILE2="$ORI_DIR"/sacCer3_ARS_oridb_confirmed_efficiency_Q2.midpoints.bed
RFILE3="$ORI_DIR"/sacCer3_ARS_oridb_confirmed_efficiency_Q3.midpoints.bed
RFILE4="$ORI_DIR"/sacCer3_ARS_oridb_confirmed_efficiency_Q4.midpoints.bed
RFILE5="$ORI2_DIR"/sacCer3_ARS_oridb_likely.midpoints.bed
RFILE6="$ORI2_DIR"/sacCer3_ARS_oridb_dubious.midpoints.bed
BW1="$BW_DIR"/tSNS_rep1_treat_pileup.bw
BW2="$BW_DIR"/tSNS_rep2_treat_pileup.bw
BW3="$BW_DIR"/iSNS_rep1_treat_pileup.bw
BW4="$BW_DIR"/iSNS_rep2_treat_pileup.bw
OUTFILE=SNSoverORI_efficiencyQuartiles_"$LENGTH"bp.png
MTX="$MTX_DIR/matrix.gz"
HMP="${OUTDIR}/heatmap_${OUTFILE}"
PRF="${OUTDIR}/profile_${OUTFILE}"

# Set logging
SCRIPT="$0"
RUNLOG="$OUTDIR"/"${OUTFILE%.*}.run.log"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

####### Generate matrix

echo "[$(date)] Starting figure generation..."
  
echo "[$(date)] Computing matrix..."

# Sanity check inputs exist
for bw in "$BW1" "$BW2" "$BW3" "$BW4"; do
  [[ -s "$bw" ]] || { echo "Missing: $bw" >&2; continue 2; }
done

computeMatrix reference-point \
  -R "$RFILE1" "$RFILE2" "$RFILE3" "$RFILE4" "$RFILE5" "$RFILE6"\
  -S "$BW1" "$BW2" "$BW3" "$BW4" \
  -o "$MTX" \
  --referencePoint center \
  -b "$LENGTH" -a "$LENGTH" \
  --samplesLabel "tSNS1" "tSNS2" "iSNS1" "iSNS2" \
  --missingDataAsZero \
  --skipZeros \
  --binSize 10 \
  --numberOfProcessors max

# Create the provenance log file
log_figure "${MTX}" "$RUN_FILE" "binSize=10, referencePoint center, missingDataAsZero, skipZeros"
{ computeMatrix --version 2>/dev/null | sed 's/^/deeptools: /' || true; } >> "${MTX%.*}.log"

echo "[$(date)] Matrix ready. Plotting heatmaps..."

plotHeatmap -m "$MTX" -o "$HMP" \
  --dpi 300 \
  --legendLocation upper-center \
  --averageTypeSummaryPlot median \
  --regionsLabel "Q1" "Q2" "Q3" "Q4" "likely" "dubious" \
  -x "Distance from center"

# Create the provenance log file
log_figure "$HMP" "$RUN_FILE"
{ plotHeatmap --version 2>/dev/null | sed 's/^/deeptools: /' || true; } >> "${HMP%.*}.log"

echo "[$(date)] Heatmap ready. Plotting profiles..."

plotProfile -m "$MTX" -o "$PRF" \
	--dpi 300 \
--averageType median \
--colors "#08519c" "#6baed6" "#fd8d3c" "#a63603" "#238b45" "#74c476" \
--yMin 0 \
--yMax 40 \
--regionsLabel Q1 Q2 Q3 Q4 likely dubious \
--legendLocation "upper-right" \
--plotHeight 8 \
--plotWidth 10


# Create the provenance log file
log_figure "$PRF" "$RUN_FILE"
{ plotProfile --version 2>/dev/null | sed 's/^/deeptools: /' || true; } >> "${PRF%.*}.log"


echo "[$(date)] Everything is done. Heatmaps in: $OUTDIR"
