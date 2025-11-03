#!/usr/bin/env bash
set -euo pipefail

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

BW_DIR="$PROJECT_ROOT/03_results/tracks"
ORI_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"
MTX_DIR="$PROJECT_ROOT/02_intermediate/matrices_SNSoverORI"
mkdir -p "$MTX_DIR"
# OUTDIR="$PROJECT_ROOT/04_figures/heatmap_SNSoverORI"
OUTDIR="$PROJECT_ROOT/06_analysis/analysis_heatmap_SNSoverORI/notebooks/exploratory/plots_referencePoint"
mkdir -p "$OUTDIR"


####### Generate matrix

RFILE1="$ORI_DIR"/sacCer3_ARS_oridb_confirmed.midpoints.bed
RFILE2="$ORI_DIR"/sacCer3_ARS_oridb_likely.midpoints.bed
RFILE3="$ORI_DIR"/sacCer3_ARS_oridb_dubious.midpoints.bed
SAMPLE1="$BW_DIR"/iSNS_rep1_raw
SAMPLE2="$BW_DIR"/iSNS_rep2_raw
SAMPLE3="$BW_DIR"/tSNS_rep1_raw
SAMPLE4="$BW_DIR"/tSNS_rep2_raw
LENGTH=5000
OUTFILE=plot_heatmaps_SNSoverORI."$LENGTH"
suffixes=( ".bigwig" ".dedup.bigwig" ".dedup_noSpikeinChrM.bigwig" )

for suffix in "${suffixes[@]}"; do
  
  printf "\nCompute Matrix for %s...\n" "$suffix"
  

  # Build input file list
  BW1="${SAMPLE1}${suffix}"
  BW2="${SAMPLE2}${suffix}"
  BW3="${SAMPLE3}${suffix}"
  BW4="${SAMPLE4}${suffix}"

  # Sanity check inputs exist
  for bw in "$BW1" "$BW2" "$BW3" "$BW4"; do
    [[ -s "$bw" ]] || { echo "Missing: $bw" >&2; continue 2; }
  done

  MTX="$MTX_DIR/matrix${suffix}.gz"              # binary matrix for plotHeatmap

  computeMatrix reference-point \
    -R "$RFILE1" "$RFILE2" "$RFILE3" \
    -S "$BW1" "$BW2" "$BW3" "$BW4" \
    -o "$MTX" \
    --referencePoint center \
    -b "$LENGTH" -a "$LENGTH" \
    --samplesLabel "iSNS1" "iSNS2" "tSNS1" "tSNS2" \
    --missingDataAsZero \
    --skipZeros \
    --binSize 10 \
    --numberOfProcessors max

  printf "\nMatrix ready.\n"
  date

  printf "\nPlot heatmaps for %s...\n" "$suffix"
  plotHeatmap -m "$MTX" -o "$OUTDIR/${OUTFILE}${suffix}.png" \
    --dpi 300 --legendLocation upper-center \
    --regionsLabel "confirmed" "likely" "dubious" \
    -x "Distance from center"

  plotProfile -m "$MTX" -o "$OUTDIR"/plot_"${OUTFILE}${suffix}".profile.png \
  	--dpi 300 \
	--averageType mean \
	--colors "#000000" "#BDB76B" "#008B8B" \
	--yMin 0 \
	--yMax 30 \
	--plotHeight 10 \
	--plotWidth 10

done

date

echo "Done. Heatmaps in: $OUTDIR"

