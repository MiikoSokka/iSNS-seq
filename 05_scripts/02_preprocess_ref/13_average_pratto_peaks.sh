#!/usr/bin/env bash
set -euo pipefail

# Averages the 5 zero-filled Pratto OriSSDS_Peaks bigwigs (produced by
# 12_convert_pratto_bedgraph_to_bigwig.sh) into one replicate-averaged peak
# signal track, via deeptools bigwigAverage (binSize=50bp default, gaps
# already zero-filled per-replicate so no NaN handling needed here).

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

PEAKS_BW_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/pratto/peaks_bigwig"
OUT="$PEAKS_BW_DIR/pratto_OriSSDS_Peaks_mean.bw"

BINSIZE=50

command -v bigwigAverage >/dev/null 2>&1 || {
  echo "Error: bigwigAverage not found in PATH (part of deeptools)." >&2
  exit 1
}

shopt -s nullglob
BW_FILES=("$PEAKS_BW_DIR"/GSM*.OriSSDS_Peaks.bw)
shopt -u nullglob

if [[ ${#BW_FILES[@]} -lt 2 ]]; then
  echo "Error: expected >=2 per-replicate peak bigwigs in $PEAKS_BW_DIR - run 12_convert_pratto_bedgraph_to_bigwig.sh first." >&2
  exit 1
fi

if [[ -s "$OUT" ]]; then
  echo "Skipping: $OUT already exists."
  exit 0
fi

echo "Averaging ${#BW_FILES[@]} pratto peak replicates..."
bigwigAverage \
  -b "${BW_FILES[@]}" \
  --binSize "$BINSIZE" \
  -p max \
  -o "$OUT"

echo "Done. Wrote: $OUT"
