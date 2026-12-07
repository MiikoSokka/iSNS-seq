#!/usr/bin/env bash
set -euo pipefail

# Replicate-averaged correlation matrix: one representative track per
# dataset/condition (li_RIAN spike-in Ctrl, li_RIAN spike-in RNaseH,
# cayrou_liftover, pratto), correlated pairwise with deeptools
# multiBigwigSummary + plotCorrelation (Spearman, 10kb bins).
#
# li_RIAN spike-in Ctrl, cayrou_liftover, and pratto use the replicate-averaged
# bigwigs produced by 01_average_replicates.sh. RNaseH is an RNase H-treated
# sample, not a Ctrl replicate, so it is kept independent here (used directly,
# not averaged into the Ctrl mean).

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

AVG_DIR="$PROJECT_ROOT/02_intermediate/bigwig_averages_RIAN_mouse_spikein"
LI_RIAN_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/li_RIAN"

MTX_DIR="$PROJECT_ROOT/02_intermediate/matrices_RIAN_mouse_spikein/averaged"
mkdir -p "$MTX_DIR"
OUTDIR="$PROJECT_ROOT/04_figures/correlation_RIAN_mouse_spikein/averaged"
mkdir -p "$OUTDIR"

BINSIZE=10000

BW=(
  "$AVG_DIR/li_RIAN_spikein_Ctrl_mean.mm10.bw"
  "$LI_RIAN_DIR/GSM8042852_mESC_Spike-in_RNASEH_pe_redup.bw"
  "$AVG_DIR/cayrou_mean.mm10.bw"
  "$AVG_DIR/pratto_mean.mm10.bw"
)
LABELS=(li_RIAN_spikein_Ctrl li_RIAN_spikein_RNaseH cayrou_liftover pratto)

MTX="$MTX_DIR/matrix.npz"
RAW="$MTX_DIR/matrix.rawCounts.tab"
HEATMAP="$OUTDIR/correlation_heatmap_averaged_spearman.png"
SCATTER="$OUTDIR/correlation_scatterplot_averaged_spearman.png"
CORMAT="$OUTDIR/correlation_matrix_averaged_spearman.tab"

RUN_FILE="$0"
RUNLOG="$OUTDIR/correlation_averaged.run.log"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

echo "[$(date)] Sanity-checking inputs..."
for bw in "${BW[@]}"; do
  if [[ ! -s "$bw" ]]; then
    echo "Missing: $bw" >&2
    echo "  (run 01_average_replicates.sh first to generate li_RIAN_spikein_Ctrl_mean.mm10.bw / cayrou_mean.mm10.bw / pratto_mean.mm10.bw)" >&2
    exit 1
  fi
done

echo "[$(date)] Computing genome-wide summary (multiBigwigSummary, binSize=${BINSIZE})..."
multiBigwigSummary bins \
  --bwfiles "${BW[@]}" \
  --labels "${LABELS[@]}" \
  --binSize "$BINSIZE" \
  -o "$MTX" \
  --outRawCounts "$RAW" \
  --numberOfProcessors max

log_figure "$MTX" "$RUN_FILE" "binSize=${BINSIZE}; 4 replicate-averaged/independent mm10 tracks: li_RIAN_spikein_Ctrl(mean Ctrl_rep1,Ctrl_rep2), li_RIAN_spikein_RNaseH(independent, not averaged), cayrou_liftover(mean rep1,rep2,rep3), pratto(mean ALL.frags.RPKM rep1-5)"
{ multiBigwigSummary --version 2>/dev/null | sed 's/^/deeptools: /' || true; } >> "${MTX%.*}.log"

echo "[$(date)] Plotting Spearman correlation heatmap..."
plotCorrelation \
  -in "$MTX" \
  --corMethod spearman \
  --whatToPlot heatmap \
  --skipZeros \
  --removeOutliers \
  --plotNumbers \
  --colorMap viridis \
  --outFileCorMatrix "$CORMAT" \
  -o "$HEATMAP"
log_figure "$HEATMAP" "$RUN_FILE" "corMethod=spearman, skipZeros, removeOutliers; matrix from $(basename "$MTX")"
{ plotCorrelation --version 2>/dev/null | sed 's/^/deeptools: /' || true; } >> "${HEATMAP%.*}.log"

echo "[$(date)] Plotting Spearman pairwise scatterplot matrix..."
plotCorrelation \
  -in "$MTX" \
  --corMethod spearman \
  --whatToPlot scatterplot \
  --skipZeros \
  --removeOutliers \
  -o "$SCATTER"
log_figure "$SCATTER" "$RUN_FILE" "corMethod=spearman, skipZeros, removeOutliers; matrix from $(basename "$MTX")"
{ plotCorrelation --version 2>/dev/null | sed 's/^/deeptools: /' || true; } >> "${SCATTER%.*}.log"

echo "[$(date)] Done. Replicate-averaged correlation outputs in: $OUTDIR"
