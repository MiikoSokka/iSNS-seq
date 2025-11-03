#!/usr/bin/env bash
set -euo pipefail

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------

BW_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"
FEAT_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"
MTX_DIR="$PROJECT_ROOT/02_intermediate/matrices_G4"
mkdir -p "$MTX_DIR"
OUTDIR="$PROJECT_ROOT/04_figures/heatmap_features/G4"
mkdir -p "$OUTDIR"

# ------------------- Set variables -------------------
LENGTH=1000
bodylength=100

# ------------------- Set filenames -------------------
RF1="$FEAT_DIR"/sacCer3.G4motifs.bed

BW1="$BW_DIR"/tSNS_rep1_treat_pileup.bw
BW2="$BW_DIR"/tSNS_rep2_treat_pileup.bw
BW3="$BW_DIR"/iSNS_rep1_treat_pileup.bw
BW4="$BW_DIR"/iSNS_rep2_treat_pileup.bw

MTX="${MTX_DIR}/G4_matrix.gz"
OUTFILE="${OUTDIR}/plot_heatmap_${LENGTH}"

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="${OUTFILE}.run.log"
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ------------------- Generate matrix -------------------
computeMatrix scale-regions \
  -R "$RF1" \
  -S "$BW1" "$BW2" "$BW3" "$BW4" \
  -o "$MTX" \
  -b "$LENGTH" -a "$LENGTH" \
  --regionBodyLength "$bodylength" \
  --samplesLabel "tSNS1" "tSNS2" "iSNS1" "iSNS2" \
  --missingDataAsZero \
  --skipZeros \
  --binSize 10 \
  --numberOfProcessors max

printf "\nMatrix ready.\n"
date

plotHeatmap -m "$MTX" -o "${OUTFILE}.png" \
  --dpi 300 \
  --averageTypeSummaryPlot median \
  --legendLocation upper-center \
  --regionsLabel "_G4" \
  -x ""

plotProfile -m "$MTX" -o "${OUTFILE}".profile.png \
	--dpi 300 \
--averageType median \
--colors "black" "black" "black" "black" \
--regionsLabel "G4" \
--yMin 0 \
--yMax 45 \
--plotHeight 10 \
--plotWidth 10

date
echo "Done. Heatmaps in: $OUTDIR"

