#!/usr/bin/env bash
set -euo pipefail

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------

BW_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/bigwigs"
PEAK_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"
FEAT_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"
MTX_DIR="$PROJECT_ROOT/02_intermediate/matrices_RNAseq"
mkdir -p "$MTX_DIR"
# OUTDIR="$PROJECT_ROOT/04_figures/heatmap_features/G4"
OUTDIR=plots
mkdir -p "$OUTDIR"

# ------------------- Set variables -------------------
LENGTH=3000
bodylength=100

# ------------------- Set filenames -------------------
BW1="${BW_DIR}/GSM4083546_wt_plus.bw"
BW2="${BW_DIR}/GSM4083546_wt_minus.bw"

PEAKS1="$PEAK_DIR"/tSNS_rep1_peaks.narrowPeak
PEAKS2="$PEAK_DIR"/tSNS_rep2_peaks.narrowPeak
PEAKS3="$PEAK_DIR"/iSNS_rep1_peaks.narrowPeak
PEAKS4="$PEAK_DIR"/iSNS_rep2_peaks.narrowPeak
ALLPEAKS=( "${PEAKS1}" "${PEAKS2}" "${PEAKS3}" "${PEAKS4}" )

TSSBED="${FEAT_DIR}/sacCer3.ensGene.mRNA_TSS.bed"

MTX="${MTX_DIR}/G4_matrix.gz"
OUTFILE="${OUTDIR}/plot_heatmap_${LENGTH}"

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="${OUTFILE}.run.log"
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ------------------- Generate pseudo strand-orientation of peaks -------------------

for f in "${ALLPEAKS[@]}"; do

  base=$(basename "${f}" .narrowPeak)

  # Peaks should be BED4; we’ll produce BED6
  cut -f1-4 "${f}" | bedtools closest -d -t first -a - -b "${TSSBED}" \
  | awk 'BEGIN{OFS="\t"} {print $1,$2,$3, $4, ".", $10}' > temp_"${base}".bed

done

RF1=temp_tSNS_rep1_peaks.bed
RF2=temp_tSNS_rep2_peaks.bed
RF3=temp_iSNS_rep1_peaks.bed
RF4=temp_iSNS_rep2_peaks.bed

# ------------------- Generate matrix -------------------
computeMatrix scale-regions \
  -R "$RF1" "$RF2" "$RF3" "$RF4" \
  -S "$BW1" "$BW2" \
  -o "$MTX" \
  -b "$LENGTH" -a "$LENGTH" \
  --regionBodyLength "$bodylength" \
  --samplesLabel "plus" "minus" \
  --missingDataAsZero \
  --skipZeros \
  --binSize 10 \
  --numberOfProcessors max

printf "\nMatrix ready.\n"
date

plotHeatmap -m "$MTX" -o "${OUTFILE}.png" \
  --dpi 300 \
  --averageTypeSummaryPlot mean \
  --legendLocation upper-center \
  --regionsLabel "tSNS1" "tSNS2" "iSNS1" "iSNS2" \
  -x ""

plotProfile -m "$MTX" -o "${OUTFILE}".profile.png \
	--dpi 300 \
--averageType mean \
--colors "red" "orange" "blue" "green" \
--regionsLabel "tSNS1" "tSNS2" "iSNS1" "iSNS2" \
--yMin 0 \
--yMax 5 \
--plotHeight 10 \
--plotWidth 10

# Remove temporary files
rm temp*

date
echo "Done. Heatmaps in: $OUTDIR"

