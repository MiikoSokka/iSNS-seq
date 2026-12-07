#!/usr/bin/env bash
set -euo pipefail

# All-individual-tracks correlation matrix: the li_RIAN spike-in tracks
# (Ctrl rep1, Ctrl rep2, RNaseH), every cayrou_liftover, and every pratto
# mm10 bigwig, correlated pairwise with deeptools multiBigwigSummary +
# plotCorrelation (Spearman, genome-wide 10kb bins).

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

LI_RIAN_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/li_RIAN"
CAYROU_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/cayrou_liftover"
PRATTO_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/pratto"

MTX_DIR="$PROJECT_ROOT/02_intermediate/matrices_RIAN_mouse_spikein/individual"
mkdir -p "$MTX_DIR"
OUTDIR="$PROJECT_ROOT/04_figures/correlation_RIAN_mouse_spikein/individual"
mkdir -p "$OUTDIR"

BINSIZE=10000

BW=(
  "$LI_RIAN_DIR/GSM8042850_mESC_Spike-in_Ctrl_rep1_pe_redup.bw"
  "$LI_RIAN_DIR/GSM8042851_mESC_Spike-in_Ctrl_rep2_pe_redup.bw"
  "$LI_RIAN_DIR/GSM8042852_mESC_Spike-in_RNASEH_pe_redup.bw"
  "$CAYROU_DIR/GSM1668878_replicate_1.mm10.bw"
  "$CAYROU_DIR/GSM1668879_replicate_2.mm10.bw"
  "$CAYROU_DIR/GSM1668880_replicate_3.mm10.bw"
  "$PRATTO_DIR/GSM4460454_mm10_wt_Rep1.ALL.frags.RPKM.bigwig"
  "$PRATTO_DIR/GSM4460455_mm10_wt_Rep2.ALL.frags.RPKM.bigwig"
  "$PRATTO_DIR/GSM4460456_mm10_wt_Rep3.ALL.frags.RPKM.bigwig"
  "$PRATTO_DIR/GSM4460457_mm10_wt_Rep4.ALL.frags.RPKM.bigwig"
  "$PRATTO_DIR/GSM4460458_mm10_wt_Rep5.ALL.frags.RPKM.bigwig"
)
LABELS=(
  li_RIAN_spikein_Ctrl_rep1 li_RIAN_spikein_Ctrl_rep2 li_RIAN_spikein_RNaseH
  cayrou_rep1 cayrou_rep2 cayrou_rep3
  pratto_rep1 pratto_rep2 pratto_rep3 pratto_rep4 pratto_rep5
)

MTX="$MTX_DIR/matrix.npz"
RAW="$MTX_DIR/matrix.rawCounts.tab"
HEATMAP="$OUTDIR/correlation_heatmap_individual_spearman.png"
SCATTER="$OUTDIR/correlation_scatterplot_individual_spearman.png"
CORMAT="$OUTDIR/correlation_matrix_individual_spearman.tab"

RUN_FILE="$0"
RUNLOG="$OUTDIR/correlation_individual.run.log"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

echo "[$(date)] Sanity-checking inputs..."
for bw in "${BW[@]}"; do
  [[ -s "$bw" ]] || { echo "Missing: $bw" >&2; exit 1; }
done

echo "[$(date)] Computing genome-wide summary (multiBigwigSummary, binSize=${BINSIZE})..."
multiBigwigSummary bins \
  --bwfiles "${BW[@]}" \
  --labels "${LABELS[@]}" \
  --binSize "$BINSIZE" \
  -o "$MTX" \
  --outRawCounts "$RAW" \
  --numberOfProcessors max

log_figure "$MTX" "$RUN_FILE" "binSize=${BINSIZE}; 11 individual mm10 bigwigs: li_RIAN spike-in(Ctrl_rep1,Ctrl_rep2,RNaseH), cayrou_liftover(rep1,rep2,rep3), pratto(ALL.frags.RPKM rep1-5)"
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

echo "[$(date)] Done. Individual-track correlation outputs in: $OUTDIR"
