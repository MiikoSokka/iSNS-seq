#!/usr/bin/env bash
set -euo pipefail

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------

BW_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"
FEAT_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"
MTX_DIR="$PROJECT_ROOT/02_intermediate/matrices_SNSoverFeatures"
mkdir -p "$MTX_DIR"
OUTDIR="$PROJECT_ROOT/06_analysis/analysis_heatmap_SNSoverFeatures/notebooks/exploratory_all/plots_allFeatures"
mkdir -p "$OUTDIR"


# ------------------- Set filenames -------------------

RF1="$FEAT_DIR"/sacCer3.ensGene.mRNA.bed
RF2="$FEAT_DIR"/sacCer3.ensGene.tRNA.bed
RF3="$FEAT_DIR"/sacCer3.ensGene.snoRNA.bed
RF4="$FEAT_DIR"/sacCer3.G4motifs.bed
RF5="$FEAT_DIR"/sacCer3.ensGene.snRNA.bed
RF6="$FEAT_DIR"/sacCer3.ensGene.ncRNA.bed
FEATURES=( "$RF1" "$RF2" "$RF3" "$RF4" "$RF5" "$RF6" )
BODY=( 1000 100 30 30 100 100 )
BW1="$BW_DIR"/tSNS_rep1_treat_pileup.bw
BW2="$BW_DIR"/tSNS_rep2_treat_pileup.bw
BW3="$BW_DIR"/iSNS_rep1_treat_pileup.bw
BW4="$BW_DIR"/iSNS_rep2_treat_pileup.bw
LENGTH=3000

# ------------------- Generate matrix -------------------

for i in "${!FEATURES[@]}"; do
  feat="${FEATURES[$i]}"
  bodylength="${BODY[$i]}"

  base=$(echo "$feat" | awk -F. '{print $(NF-1)}')



  MTX="${MTX_DIR}/${base}_matrix.gz"
  OUTFILE="${OUTDIR}/plot_heatmap_${base}_${LENGTH}"

  computeMatrix scale-regions \
    -R "$feat" \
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
    --regionsLabel "$base" \
    -x ""

  # plotProfile -m "$MTX" -o "$OUTDIR"/plot_"${OUTFILE}".profile.png \
  # 	--dpi 300 \
  # --averageType mean \
  # --yMin 0 \
  # --yMax 40 \
  # --plotHeight 10 \
  # --plotWidth 10
done

date

echo "Done. Heatmaps in: $OUTDIR"

