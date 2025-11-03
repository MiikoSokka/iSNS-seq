#!/usr/bin/env bash
set -euo pipefail

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------

BW_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"
FEAT_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"
MTX_DIR="$PROJECT_ROOT/02_intermediate/matrices_tRNAsEtAl"
mkdir -p "$MTX_DIR"
OUTDIR="$PROJECT_ROOT/04_figures/heatmap_features/tRNAsEtAl"
mkdir -p "$OUTDIR"

# ------------------- Set filenames -------------------

RF1="$FEAT_DIR"/sacCer3.ensGene.tRNA.bed
RF2="$FEAT_DIR"/sacCer3.ensGene.snRNA.bed
RF3="$FEAT_DIR"/sacCer3.ensGene.ncRNA.bed
RF4="$FEAT_DIR"/sacCer3.ensGene.snoRNA.bed

BW1="$BW_DIR"/tSNS_rep1_treat_pileup.bw
BW2="$BW_DIR"/tSNS_rep2_treat_pileup.bw
BW3="$BW_DIR"/iSNS_rep1_treat_pileup.bw
BW4="$BW_DIR"/iSNS_rep2_treat_pileup.bw

LENGTH=2000
bodylength=500

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="${OUTDIR}/run.log"
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1


# ------------------- Generate matrix -------------------

MTX="${MTX_DIR}/G4_matrix.gz"
OUTFILE="${OUTDIR}/plot_heatmap_${LENGTH}"

computeMatrix scale-regions \
  -R "$RF1" "$RF2" "$RF3" "$RF4"\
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
  --legendLocation upper-center \
  --averageTypeSummaryPlot median \
  --regionsLabel "tRNA" "snRNA" "ncRNA" "snoRNA" \
  -x ""

plotProfile -m "$MTX" -o "${OUTFILE}".profile.png \
	--dpi 300 \
  --averageType median \
  --regionsLabel "tRNA" "snoRNA" "ncRNA" "snRNA" \
  --colors "#d31f11" "#f47a00" "#62c8d3" "#007191" \
  --yMin 0 \
  --yMax 210 \
  --plotHeight 7 \
  --plotWidth 7

date
echo "Done. Heatmaps in: $OUTDIR"

