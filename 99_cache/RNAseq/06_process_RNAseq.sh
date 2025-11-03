#!/usr/bin/env bash
set -euo pipefail

# Generate a sum of the RNAseq minus and plus bigwig files
# Convert bigwigs to bedgraph and remove then remove chromosomes '2-micron' and 'chrMito' and save as 'modified'

# ------------------- Define git root -------------------
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi


# ------------------- Define filepaths -------------------
BW_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/bigwigs"

BW1="${BW_DIR}/GSM4083546_wt_plus.bw"
BW2="${BW_DIR}/GSM4083546_wt_minus.bw"

OUT="${BW_DIR}/GSM4083546_wt_sum.bw"

# ------------------- Sum the bigwig strands -------------------

echo "Summing up bigwigs..."

bigwigCompare \
  --bigwig1 "$BW1" \
  --bigwig2 "$BW2" \
  --operation add \
  --outFileName "$OUT" \
  --binSize 1 \
  --skipNonCoveredRegions


# ------------------- Convert bigwigs to bedgraph -------------------

for i in "${BW1}" "${BW2}" "${OUT}"; do
  echo "Converting "${i}"..."
  base=$(basename "${i}" .bw)
  bigWigToBedGraph "${i}" "${BW_DIR}/${base}".bedgraph

  egrep -v "2-micron|chrMito" "${BW_DIR}/${base}".bedgraph | sort  -k1,1 -k2,2n > "${BW_DIR}/${base}"_modified.bedgraph

done

echo "All done"