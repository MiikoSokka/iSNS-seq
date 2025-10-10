#!/usr/bin/env bash
# Remove chrM, BKGmimic, and SNSmimic alignments from deduplicated BAMs.
# Output BAMs saved as <sample>_noSpikeinChrM.bam under bam_dedup_noSpikeinChrM.

set -euo pipefail

# Detect project root
PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"

INDIR="$PROJECT_ROOT/02_intermediate/bam_dedup"
OUTDIR="$PROJECT_ROOT/02_intermediate/bam_dedup_noSpikeinChrM"
mkdir -p "$OUTDIR"

# Iterate through dedup BAMs
for bam in "$INDIR"/*dedup.bam; do
  [ -e "$bam" ] || continue  # skip if none found
  base=$(basename "$bam" .bam)
  out="$OUTDIR/${base}_noSpikeinChrM.bam"

  echo "[INFO] Filtering $base..."
  samtools view -b "$bam" \
    -o "$out" \
    -h \
    $(samtools idxstats "$bam" | cut -f1 | grep -Ev '^(chrM|BKGmimic|SNSmimic|\*)$')

  samtools index "$out"
done

echo "[DONE] Filtered BAMs saved to: $OUTDIR"
