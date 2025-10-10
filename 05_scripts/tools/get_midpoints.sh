#!/usr/bin/env bash
set -euo pipefail
#
# -----------------------------------------------------------------------------
# Script Name: get_midpoints.sh
#
# Description:
#   This script computes single-base midpoints for each interval in a BED file.
#   It preserves all original columns but updates the 2nd (start) and 3rd (end)
#   coordinates so that each region becomes a 1-bp interval centered at the
#   midpoint. The midpoint is calculated in BED's 0-based, half-open convention.
#
#   Example:
#       Input interval:  chrI   100   200
#       Output interval: chrI   150   151
#
#   Usage:
#       ./get_midpoints.sh input.bed
#
#   Output:
#       input.midpoints.bed  (same directory as input)
#
# -----------------------------------------------------------------------------

# --- Input validation ---
if [ $# -ne 1 ]; then
  echo "Usage: $0 <input.bed>" >&2
  exit 1
fi

INFILE="$1"
OUTFILE="${INFILE%.bed}.midpoints.bed"

# --- Generate midpoint BED ---
awk 'BEGIN{OFS="\t"}
     # Pass header lines (track/browser/comments) unchanged
     /^track|^browser|^#/ {print; next}
     {
       mid = int(($2 + $3) / 2);  # 0-based midpoint
       $2 = mid;                  # new start
       $3 = mid + 1;              # new end (1-bp interval)
       print                      # preserve all other columns
     }' "$INFILE" \
| sort -k1,1 -k2,2n > "$OUTFILE"

echo "✅ Midpoints written to: $OUTFILE"
