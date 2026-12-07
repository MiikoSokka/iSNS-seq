#!/usr/bin/env bash
set -euo pipefail

# Generates replicate-averaged bigwigs for the mouse RIAN-spike-in-vs-published
# correlation analysis:
#   li_RIAN_spikein_Ctrl_mean.mm10.bw = mean(Spike-in_Ctrl_rep1, Spike-in_Ctrl_rep2)
#   cayrou_mean.mm10.bw               = mean(replicate_1, replicate_2, replicate_3)
#   pratto_mean.mm10.bw                = mean(WT_Rep1..WT_Rep5 ALL.frags.RPKM)
# RNaseH (GSM8042852) is an RNase H-treated sample, not a biological replicate
# of the Ctrl condition, so it is NOT averaged in here - 03_correlation_averaged.sh
# uses it directly as its own independent track alongside the Ctrl mean.
# Pratto (GSE148327) fragment-coverage bigwigs (ALL.frags.RPKM, one per
# replicate) - NOT the OriSSDS_Peaks bedgraphs, which are called peak sets
# rather than continuous signal and aren't meaningful to correlate here.

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

LI_RIAN_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/li_RIAN"
CAYROU_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/cayrou_liftover"
PRATTO_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/pratto"
GENOME_DIR="$PROJECT_ROOT/00_raw/ref/mm10/genomes"
GENOMEFILE="$GENOME_DIR/mm10.chrom.sizes"
OUTDIR="$PROJECT_ROOT/02_intermediate/bigwig_averages_RIAN_mouse_spikein"
mkdir -p "$OUTDIR"

BINSIZE=10000

AVG_HELPER="$PROJECT_ROOT/05_scripts/tools/average_bigwigs.sh"
[[ -x "$AVG_HELPER" ]] || chmod +x "$AVG_HELPER" 2>/dev/null || true
[[ -f "$AVG_HELPER" ]] || { echo "Error: helper not found: $AVG_HELPER" >&2; exit 1; }

# Fetch mm10.chrom.sizes if not already present
if [[ ! -s "$GENOMEFILE" ]]; then
  echo "Downloading mm10 chrom.sizes to $GENOMEFILE"
  mkdir -p "$GENOME_DIR"
  curl -fL -o "$GENOMEFILE" "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes"
fi

RUN_FILE="$0"
RUNLOG="$OUTDIR/average_replicates.run.log"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

echo "[$(date)] Averaging li_RIAN spike-in Ctrl tracks (Ctrl rep1, Ctrl rep2)..."
LI_RIAN_OUT="$OUTDIR/li_RIAN_spikein_Ctrl_mean.mm10.bw"
if [[ -s "$LI_RIAN_OUT" ]]; then
  echo "Skipping: $LI_RIAN_OUT already exists."
else
  "$AVG_HELPER" "$BINSIZE" "$GENOMEFILE" "$LI_RIAN_OUT" \
    "$LI_RIAN_DIR/GSM8042850_mESC_Spike-in_Ctrl_rep1_pe_redup.bw" \
    "$LI_RIAN_DIR/GSM8042851_mESC_Spike-in_Ctrl_rep2_pe_redup.bw"
  log_figure "$LI_RIAN_OUT" "$RUN_FILE" "binSize=${BINSIZE}, mean of Spike-in_Ctrl_rep1/rep2 via multiBigwigSummary bins (RNaseH excluded - not a Ctrl replicate)"
fi

echo "[$(date)] Averaging cayrou_liftover replicates (1, 2, 3)..."
CAYROU_OUT="$OUTDIR/cayrou_mean.mm10.bw"
if [[ -s "$CAYROU_OUT" ]]; then
  echo "Skipping: $CAYROU_OUT already exists."
else
  "$AVG_HELPER" "$BINSIZE" "$GENOMEFILE" "$CAYROU_OUT" \
    "$CAYROU_DIR/GSM1668878_replicate_1.mm10.bw" \
    "$CAYROU_DIR/GSM1668879_replicate_2.mm10.bw" \
    "$CAYROU_DIR/GSM1668880_replicate_3.mm10.bw"
  log_figure "$CAYROU_OUT" "$RUN_FILE" "binSize=${BINSIZE}, mean of replicate_1/2/3 via multiBigwigSummary bins"
fi

echo "[$(date)] Averaging pratto ALL.frags.RPKM replicates (Rep1..Rep5)..."
PRATTO_OUT="$OUTDIR/pratto_mean.mm10.bw"
if [[ -s "$PRATTO_OUT" ]]; then
  echo "Skipping: $PRATTO_OUT already exists."
else
  PRATTO_BW=(
    "$PRATTO_DIR/GSM4460454_mm10_wt_Rep1.ALL.frags.RPKM.bigwig"
    "$PRATTO_DIR/GSM4460455_mm10_wt_Rep2.ALL.frags.RPKM.bigwig"
    "$PRATTO_DIR/GSM4460456_mm10_wt_Rep3.ALL.frags.RPKM.bigwig"
    "$PRATTO_DIR/GSM4460457_mm10_wt_Rep4.ALL.frags.RPKM.bigwig"
    "$PRATTO_DIR/GSM4460458_mm10_wt_Rep5.ALL.frags.RPKM.bigwig"
  )
  "$AVG_HELPER" "$BINSIZE" "$GENOMEFILE" "$PRATTO_OUT" "${PRATTO_BW[@]}"
  log_figure "$PRATTO_OUT" "$RUN_FILE" "binSize=${BINSIZE}, mean of 5 pratto ALL.frags.RPKM replicates via multiBigwigSummary bins"
fi

echo "[$(date)] Done. Averaged bigwigs in: $OUTDIR"
