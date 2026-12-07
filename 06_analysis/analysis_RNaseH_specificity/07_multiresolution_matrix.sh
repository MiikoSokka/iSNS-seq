#!/usr/bin/env bash
set -euo pipefail

# Rerun of STEP 1's genome-wide binning at coarser resolutions (10kb, 100kb,
# 1Mb), to check whether the correlation results (see 08) are stable across
# scales or specific to the 1000bp bins used in 01/05. Same 13 tracks as
# STEP 1, no blacklist (same rationale as 01).
#
# These bin sizes are all much cheaper than the primary 1000bp run - 10kb
# has 100x fewer bins, 100kb 10,000x fewer, 1Mb 1,000,000x fewer - so this
# whole script should finish in well under the ~2.5h the 1000bp matrix took.

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

LI_RIAN_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/li_RIAN"
PRATTO_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/pratto"
CAYROU_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/cayrou_liftover"

OUTDIR="$PROJECT_ROOT/02_intermediate/RNaseH_specificity/multires"
mkdir -p "$OUTDIR"

BW=(
  "$LI_RIAN_DIR/GSM8042850_mESC_Spike-in_Ctrl_rep1_pe_redup.bw"
  "$LI_RIAN_DIR/GSM8042851_mESC_Spike-in_Ctrl_rep2_pe_redup.bw"
  "$LI_RIAN_DIR/GSM8042852_mESC_Spike-in_RNASEH_pe_redup.bw"
  "$PRATTO_DIR/GSM4460454_mm10_wt_Rep1.ALL.frags.RPKM.bigwig"
  "$PRATTO_DIR/GSM4460455_mm10_wt_Rep2.ALL.frags.RPKM.bigwig"
  "$PRATTO_DIR/GSM4460456_mm10_wt_Rep3.ALL.frags.RPKM.bigwig"
  "$PRATTO_DIR/GSM4460457_mm10_wt_Rep4.ALL.frags.RPKM.bigwig"
  "$PRATTO_DIR/GSM4460458_mm10_wt_Rep5.ALL.frags.RPKM.bigwig"
  "$PRATTO_DIR/GSM4460454_mm10_wt_Rep1.POS.frags.RPKM.bigwig"
  "$PRATTO_DIR/GSM4460454_mm10_wt_Rep1.NEG.frags.RPKM.bigwig"
  "$CAYROU_DIR/GSM1668878_replicate_1.mm10.bw"
  "$CAYROU_DIR/GSM1668879_replicate_2.mm10.bw"
  "$CAYROU_DIR/GSM1668880_replicate_3.mm10.bw"
)
LABELS=(
  li_RIAN_Ctrl_rep1 li_RIAN_Ctrl_rep2 li_RIAN_RNaseH
  pratto_ALL_rep1 pratto_ALL_rep2 pratto_ALL_rep3 pratto_ALL_rep4 pratto_ALL_rep5
  pratto_POS_rep1 pratto_NEG_rep1
  cayrou_rep1 cayrou_rep2 cayrou_rep3
)

for bw in "${BW[@]}"; do
  [[ -s "$bw" ]] || { echo "Missing: $bw" >&2; exit 1; }
done

# binSize:label pairs
RESOLUTIONS=(10000:10kb 100000:100kb 1000000:1Mb)

RUN_FILE="$0"
RUNLOG="$OUTDIR/07_multiresolution_matrix.run.log"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

for pair in "${RESOLUTIONS[@]}"; do
  BINSIZE="${pair%%:*}"
  LABEL="${pair##*:}"
  MTX="$OUTDIR/matrix_${LABEL}.npz"
  RAW="$OUTDIR/matrix_${LABEL}.rawCounts.tab"

  if [[ -s "$RAW" ]]; then
    echo "[$(date)] Skipping ${LABEL} (binSize=${BINSIZE}): $RAW already exists."
    continue
  fi

  echo "[$(date)] Computing matrix at ${LABEL} (binSize=${BINSIZE})..."
  multiBigwigSummary bins \
    --bwfiles "${BW[@]}" \
    --labels "${LABELS[@]}" \
    --binSize "$BINSIZE" \
    -o "$MTX" \
    --outRawCounts "$RAW" \
    --numberOfProcessors max

  log_figure "$MTX" "$RUN_FILE" "binSize=${BINSIZE} (${LABEL}); same 13 mm10 tracks as 01_multiBigwigSummary_matrix.sh; no blacklist available"
done

echo "[$(date)] Done. Multi-resolution matrices in: $OUTDIR"
