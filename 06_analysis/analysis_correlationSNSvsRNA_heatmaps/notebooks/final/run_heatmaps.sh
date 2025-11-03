#!/usr/bin/env bash
set -euo pipefail

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------
Z_DIR="$PROJECT_ROOT/03_results/RNAseqCorrelations"
SNS_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"
OUTDIR="$PROJECT_ROOT/04_figures/correlation_heatmap_SNS_RNAseq"
mkdir -p "$OUTDIR"

# ------------------- Set filenames -------------------
RNA="${Z_DIR}/GSE162197_EV1_WT_ZscoredSignalOverGenes.bed"

# ------------------- Set variables and paths for heatmap -------------------
LENGTH=2000
bodylength=500

BW1="${SNS_DIR}/tSNS_rep1_treat_pileup.bw"
BW2="${SNS_DIR}/tSNS_rep2_treat_pileup.bw"
BW3="${SNS_DIR}/iSNS_rep1_treat_pileup.bw"
BW4="${SNS_DIR}/iSNS_rep2_treat_pileup.bw"

MTX_DIR="$PROJECT_ROOT/02_intermediate/matrices_RNAseq"
mkdir -p "$MTX_DIR"
MTX="${MTX_DIR}/matrix.gz"

OUTFILE="${OUTDIR}/plot_heatmap_${LENGTH}"

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="$OUTDIR"/run.log
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ------------------- Filter Zscores > 2 for genes -------------------
awk -v OFS="\t" ' $7 >= 2 ' "$RNA" > temp_genesWithZover2.bed

RF=temp_genesWithZover2.bed

# ------------------- Generate heatmaps -------------------
echo "Generating matrix..."

if [[ ! -e "$MTX" ]]; then
  computeMatrix scale-regions \
    -R "$RF" \
    -S "$BW1" "$BW2" "$BW3" "$BW4"\
    -o "$MTX" \
    -b "$LENGTH" -a "$LENGTH" \
    --regionBodyLength "$bodylength" \
    --samplesLabel "tSNS1" "tSNS2" "iSNS1" "iSNS2"\
    --missingDataAsZero \
    --skipZeros \
    --binSize 10 \
    --numberOfProcessors max

  echo "Matrix ready."

else
    echo "File $(basename "$MTX") already exists. Skipping generating matrix."
fi

date

echo "Plotting heatmap and profile..."

plotHeatmap -m "$MTX" -o "${OUTFILE}.png" \
  --dpi 300 \
  --averageTypeSummaryPlot mean \
  --legendLocation upper-center \
  --samplesLabel "tSNS1" "tSNS2" "iSNS1" "iSNS2" \
  -x ""

plotProfile -m "$MTX" -o "${OUTFILE}".profile.png \
  --dpi 300 \
  --averageType median \
  --samplesLabel "tSNS1" "tSNS2" "iSNS1" "iSNS2" \
  --color "#2c2e7d" "#2c2e7d" "#2c2e7d" "#2c2e7d" \
  --yMin 0 \
  --yMax 60 \
  --plotHeight 7 \
  --plotWidth 7

rm temp*

date
echo "All done."

