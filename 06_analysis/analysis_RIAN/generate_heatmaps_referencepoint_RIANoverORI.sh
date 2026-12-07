#!/usr/bin/env bash
set -euo pipefail

# Set the project root
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# Set directory paths
RUN_DIR=$(pwd)
BW_DIR="$PROJECT_ROOT/00_raw/ref/hg38/published/GSE254471_RAW"
PEAK_DIR="$PROJECT_ROOT/00_raw/ref/hg38/published/GSE128477_RAW"
GENOME_DIR="$PROJECT_ROOT/00_raw/ref/hg38/genomes"
BLACKLIST_DIR="$PROJECT_ROOT/00_raw/ref/hg38/annotations"
MTX_DIR="$PROJECT_ROOT/02_intermediate/matrices_RIANoverORI/GSE128477"
mkdir -p "$MTX_DIR"
OUTDIR="$PROJECT_ROOT/04_figures/heatmap_RIANoverORI/GSE128477"
mkdir -p "$OUTDIR"

# Set variables
LENGTH=5000
SEED=42

# Set file paths
RUN_FILE="${RUN_DIR}/generate_heatmaps_referencepoint_RIANoverORI.sh"
GENOMEFILE="$GENOME_DIR/hg38.chrom.sizes"
BLACKLIST="$BLACKLIST_DIR/hg38-blacklist.v2.bed"
CORE_BED="$PEAK_DIR"/GSE128477_Core_origins_hg38.bed
STOCH_BED="$PEAK_DIR"/GSE128477_Stochastic_origins_hg38.bed
CORE_FILT="${CORE_BED%.bed}.blacklistFiltered.bed"
STOCH_FILT="${STOCH_BED%.bed}.blacklistFiltered.bed"
CORE_SHUF="${CORE_FILT%.bed}.shuffled.bed"
STOCH_SHUF="${STOCH_FILT%.bed}.shuffled.bed"
RFILE1="${CORE_FILT%.bed}.midpoints.bed"
RFILE2="${CORE_SHUF%.bed}.midpoints.bed"
RFILE3="${STOCH_FILT%.bed}.midpoints.bed"
RFILE4="${STOCH_SHUF%.bed}.midpoints.bed"
BW1="$BW_DIR"/GSM8042853_HEK293T_WT_rep1_pe_redup.bw
BW2="$BW_DIR"/GSM8042854_HEK293T_WT_rep2_pe_redup.bw
BW3="$BW_DIR"/GSM8042857_HEK293T-100U-RNASEH_pe_redup.bw
BW4="$BW_DIR"/GSM8042858_HEK293T_Spike-in_Ctrl_rep1_pe_redup.bw
BW5="$BW_DIR"/GSM8042859_HEK293T_Spike-in_Ctrl_rep2_pe_redup.bw
BW6="$BW_DIR"/GSM8042860_HEK293T_Spike-in_RNASEH_pe_redup.bw
OUTFILE=RIANoverORI_"$LENGTH"bp.png
MTX="$MTX_DIR/matrix.gz"
HMP="${OUTDIR}/heatmap_${OUTFILE}"
PRF="${OUTDIR}/profile_${OUTFILE}"

# Set logging
SCRIPT="$0"
RUNLOG="$OUTDIR"/"${OUTFILE%.*}.run.log"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

####### Filter real origin sets against the ENCODE blacklist

echo "[$(date)] Filtering Core/Stochastic origins against ENCODE blacklist..."

command -v intersectBed >/dev/null 2>&1 || {
  echo "Error: intersectBed not found in PATH. Install bedtools first." >&2
  exit 1
}
command -v shuffleBed >/dev/null 2>&1 || {
  echo "Error: shuffleBed not found in PATH. Install bedtools first." >&2
  exit 1
}
[[ -s "$GENOMEFILE" ]] || { echo "Missing: $GENOMEFILE" >&2; exit 1; }
[[ -s "$BLACKLIST" ]] || { echo "Missing: $BLACKLIST" >&2; exit 1; }

if [[ -f "$CORE_FILT" ]]; then
  echo "Skipping: $CORE_FILT already exists."
else
  intersectBed -v -a "$CORE_BED" -b "$BLACKLIST" | sort -k1,1 -k2,2n > "$CORE_FILT"
  echo "  -> Saved as: $CORE_FILT ($(wc -l < "$CORE_FILT" | tr -d ' ') / $(wc -l < "$CORE_BED" | tr -d ' ') origins retained)"
fi

if [[ -f "$STOCH_FILT" ]]; then
  echo "Skipping: $STOCH_FILT already exists."
else
  intersectBed -v -a "$STOCH_BED" -b "$BLACKLIST" | sort -k1,1 -k2,2n > "$STOCH_FILT"
  echo "  -> Saved as: $STOCH_FILT ($(wc -l < "$STOCH_FILT" | tr -d ' ') / $(wc -l < "$STOCH_BED" | tr -d ' ') origins retained)"
fi

####### Generate shuffled controls

echo "[$(date)] Generating shuffled controls (excluding ENCODE blacklist)..."

if [[ -f "$CORE_SHUF" ]]; then
  echo "Skipping: $CORE_SHUF already exists."
else
  echo "Shuffling: $CORE_FILT"
  shuffleBed -i "$CORE_FILT" -g "$GENOMEFILE" -excl "$BLACKLIST" -noOverlapping -maxTries 5000 -seed "$SEED" \
    | sort -k1,1 -k2,2n > "$CORE_SHUF"
  echo "  -> Saved as: $CORE_SHUF"
fi

if [[ -f "$STOCH_SHUF" ]]; then
  echo "Skipping: $STOCH_SHUF already exists."
else
  echo "Shuffling: $STOCH_FILT"
  shuffleBed -i "$STOCH_FILT" -g "$GENOMEFILE" -excl "$BLACKLIST" -noOverlapping -maxTries 5000 -seed "$SEED" \
    | sort -k1,1 -k2,2n > "$STOCH_SHUF"
  echo "  -> Saved as: $STOCH_SHUF"
fi

####### Generate midpoints

echo "[$(date)] Computing midpoints..."

for bed in "$CORE_FILT" "$CORE_SHUF" "$STOCH_FILT" "$STOCH_SHUF"; do
  mid="${bed%.bed}.midpoints.bed"
  if [[ -f "$mid" ]]; then
    echo "Skipping: $mid already exists."
  else
    bash "$PROJECT_ROOT/05_scripts/tools/get_midpoints.sh" "$bed"
  fi
done

####### Generate matrix

echo "[$(date)] Starting figure generation..."

echo "[$(date)] Computing matrix..."

# Sanity check inputs exist
for bw in "$BW1" "$BW2" "$BW3" "$BW4" "$BW5" "$BW6"; do
  [[ -s "$bw" ]] || { echo "Missing: $bw" >&2; continue 2; }
done

computeMatrix reference-point \
  -R "$RFILE1" "$RFILE2" "$RFILE3" "$RFILE4" \
  -S "$BW1" "$BW2" "$BW3" "$BW4" "$BW5" "$BW6" \
  -o "$MTX" \
  --referencePoint center \
  -b "$LENGTH" -a "$LENGTH" \
  --samplesLabel "WT_rep1" "WT_rep2" "RNaseH_100U" "SpikeinCtrl_rep1" "SpikeinCtrl_rep2" "SpikeinRNaseH" \
  --missingDataAsZero \
  --skipZeros \
  --binSize 10 \
  --numberOfProcessors max

# Create the provenance log file
log_figure "${MTX}" "$RUN_FILE" "binSize=10, referencePoint center, missingDataAsZero, skipZeros; Core/Stochastic origins blacklist-filtered (intersectBed -v vs ENCODE hg38-blacklist.v2) before use; shuffled controls generated from the filtered sets: bedtools shuffle -excl ENCODE hg38-blacklist.v2, -noOverlapping, seed=$SEED"
{ computeMatrix --version 2>/dev/null | sed 's/^/deeptools: /' || true; } >> "${MTX%.*}.log"

echo "[$(date)] Matrix ready. Plotting heatmaps..."

plotHeatmap -m "$MTX" -o "$HMP" \
  --dpi 300 \
  --legendLocation upper-center \
  --averageTypeSummaryPlot median \
  --regionsLabel "Core" "Core_shuffled" "Stochastic" "Stochastic_shuffled" \
  -x "Distance from center"

# Create the provenance log file
log_figure "$HMP" "$RUN_FILE"
{ plotHeatmap --version 2>/dev/null | sed 's/^/deeptools: /' || true; } >> "${HMP%.*}.log"

echo "[$(date)] Heatmap ready. Plotting profiles..."

plotProfile -m "$MTX" -o "$PRF" \
	--dpi 300 \
	--averageType median \
	--colors "#08519c" "#6baed6" "#fd8d3c" "#a63603" \
	--regionsLabel Core Core_shuffled Stochastic Stochastic_shuffled \
	--legendLocation "upper-right" \
	--plotHeight 8 \
	--plotWidth 10


# Create the provenance log file
log_figure "$PRF" "$RUN_FILE"
{ plotProfile --version 2>/dev/null | sed 's/^/deeptools: /' || true; } >> "${PRF%.*}.log"


echo "[$(date)] Everything is done. Heatmaps in: $OUTDIR"
