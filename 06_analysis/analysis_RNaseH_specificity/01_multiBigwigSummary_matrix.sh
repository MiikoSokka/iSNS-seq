#!/usr/bin/env bash
set -euo pipefail

# STEP 1 - Genome-wide binning.
#
# Runs deeptools multiBigwigSummary (bins mode, 1000bp, mm10) across:
#   - li_RIAN spike-in Ctrl rep1, rep2 (untreated)
#   - li_RIAN spike-in RNaseH (single replicate - only one is available)
#   - Pratto ALL.frags.RPKM rep1..rep5 (5 biological replicates)
#   - Pratto POS/NEG.frags.RPKM rep1 (strand split, rep1 only - that's the
#     only replicate for which POS/NEG were fetched into this repo; useful
#     for a strand-specific look since R-loops are inherently strand-biased)
#   - Cayrou et al. liftover rep1, rep2, rep3
#
# No mm10 ENCODE blacklist was found anywhere in this repo
# (00_raw/ref/mm10/annotations does not exist, unlike hg38's
# 00_raw/ref/hg38/annotations/hg38-blacklist.v2.bed) - proceeding WITHOUT
# blacklist filtering, per instruction to note this rather than fetch one.
#
# Output: matrix.npz (deeptools native, feeds plotCorrelation/plotPCA if
# needed later) and matrix.rawCounts.tab (plain TSV for pandas in steps 2-6).

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

LI_RIAN_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/li_RIAN"
PRATTO_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/pratto"
CAYROU_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/cayrou_liftover"
BLACKLIST_DIR="$PROJECT_ROOT/00_raw/ref/mm10/annotations"

OUTDIR="$PROJECT_ROOT/02_intermediate/RNaseH_specificity"
mkdir -p "$OUTDIR"

BINSIZE=1000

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

MTX="$OUTDIR/matrix.npz"
RAW="$OUTDIR/matrix.rawCounts.tab"

RUN_FILE="$0"
RUNLOG="$OUTDIR/01_multiBigwigSummary_matrix.run.log"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

echo "[$(date)] Sanity-checking inputs..."
for bw in "${BW[@]}"; do
  [[ -s "$bw" ]] || { echo "Missing: $bw" >&2; exit 1; }
done

BLACKLIST_ARGS=()
if [[ -s "$BLACKLIST_DIR/mm10-blacklist.v2.bed" ]]; then
  BLACKLIST_ARGS=(--blackListFileName "$BLACKLIST_DIR/mm10-blacklist.v2.bed")
  echo "Using blacklist: $BLACKLIST_DIR/mm10-blacklist.v2.bed"
else
  echo "NOTE: no mm10 blacklist bed found in $BLACKLIST_DIR - proceeding WITHOUT blacklist filtering."
fi

echo "[$(date)] Computing genome-wide matrix (multiBigwigSummary, binSize=${BINSIZE}bp, ${#BW[@]} tracks)..."
echo "This covers ~2.7M bins x ${#BW[@]} tracks and can take on the order of 30-60+ minutes."
multiBigwigSummary bins \
  --bwfiles "${BW[@]}" \
  --labels "${LABELS[@]}" \
  --binSize "$BINSIZE" \
  ${BLACKLIST_ARGS[@]+"${BLACKLIST_ARGS[@]}"} \
  -o "$MTX" \
  --outRawCounts "$RAW" \
  --numberOfProcessors max

log_figure "$MTX" "$RUN_FILE" "binSize=${BINSIZE}; ${#BW[@]} mm10 tracks: li_RIAN Ctrl rep1/rep2 + RNaseH, pratto ALL rep1-5 + POS/NEG rep1, cayrou rep1/2/3; no blacklist available"
{ multiBigwigSummary --version 2>/dev/null | sed 's/^/deeptools: /' || true; } >> "${MTX%.*}.log"

echo "[$(date)] Done."
echo "  npz matrix: $MTX"
echo "  raw counts: $RAW"
