#!/usr/bin/env bash
set -euo pipefail

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

GSIZE="${GSIZE:-12000000}"  # sacCer3 effective genome size (override if needed)

BAM_DIR="$PROJECT_ROOT/02_intermediate"
OUTDIR="$PROJECT_ROOT/03_results/tracks"
mkdir -p "$OUTDIR"

command -v bamCoverage >/dev/null 2>&1 || { echo "bamCoverage not found in PATH"; exit 127; }

# Find only *raw.bam and *dedup.bam safely (handles spaces/newlines)
find "$BAM_DIR" -type f \( -name '*raw.bam' -o -name '*dedup.bam' \) -print0 \
| while IFS= read -r -d '' bam; do
  base="$(basename "${bam%.bam}")"
  out="$OUTDIR/${base}.bedGraph"
  echo "[${base}] -> $out"
  bamCoverage -b "$bam" -o "$out" \
    --binSize 50 \
    --outFileFormat bedgraph \
    --numberOfProcessors max \
    --effectiveGenomeSize "$GSIZE" \
    --normalizeUsing CPM \
    --skipNonCoveredRegions \
    --extendReads \
    --centerReads
done

echo "Done. Tracks in: $OUTDIR"
