#!/usr/bin/env bash
# Adds Time-course_efficiency values from efficiency_sacCer3.tsv to the
# confirmed ARS/oriDB bed ranges, matching by genomic overlap.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EFF_TSV="$SCRIPT_DIR/efficiency_sacCer3.tsv"
ARS_BED="$SCRIPT_DIR/../../../../00_raw/ref/sacCer3/annotations/sacCer3_ARS_oridb_confirmed.bed"
OUT_BED="$SCRIPT_DIR/sacCer3_ARS_oridb_confirmed_with_origin_efficiencies.bed"

if [[ ! -f "$EFF_TSV" ]]; then
  echo "Error: efficiency file not found: $EFF_TSV" >&2
  exit 1
fi
if [[ ! -f "$ARS_BED" ]]; then
  echo "Error: ARS bed file not found: $ARS_BED" >&2
  exit 1
fi
if ! command -v bedtools >/dev/null 2>&1; then
  echo "Error: bedtools not found in PATH." >&2
  exit 1
fi

WORKDIR="$(mktemp -d)"
trap 'rm -rf "$WORKDIR"' EXIT

EFF_BED="$WORKDIR/efficiency_sacCer3.bed"
ARS_SORTED="$WORKDIR/ars.sorted.bed"
EFF_SORTED="$WORKDIR/efficiency.sorted.bed"

# Convert efficiency tsv (1-based Position) to a 1bp BED interval.
tail -n +2 "$EFF_TSV" | awk 'BEGIN{FS=OFS="\t"} {print $1, $2-1, $2, $3}' > "$EFF_BED"

sort -k1,1 -k2,2n "$ARS_BED" > "$ARS_SORTED"
sort -k1,1 -k2,2n "$EFF_BED" > "$EFF_SORTED"

# For each ARS range, collapse overlapping efficiency values (comma-delimited
# if more than one falls within the range; "." if none).
{
  printf '#Chromosome\tStart\tEnd\tName\tTime-course_efficiency\n'
  bedtools map -a "$ARS_SORTED" -b "$EFF_SORTED" -c 4 -o collapse -null "."
} > "$OUT_BED"

echo "Wrote $OUT_BED" >&2
