#!/usr/bin/env bash
set -euo pipefail

usage() {
  echo "Usage: $0 /path/to/input.wig /path/to/chain.gz /path/to/target.chrom.sizes /path/to/output.bw" >&2
  exit 1
}

if [[ $# -ne 4 ]]; then
  usage
fi

IN="$1"
CHAIN="$2"
SIZES="$3"
OUT="$4"

for f in "$IN" "$CHAIN" "$SIZES"; do
  if [[ ! -s "$f" ]]; then
    echo "Error: input file not found or empty: $f" >&2
    exit 2
  fi
done

for tool in liftOver bedGraphToBigWig bedtools awk sort; do
  command -v "$tool" >/dev/null 2>&1 || {
    echo "Error: required tool not found in PATH: $tool" >&2
    exit 3
  }
done

mkdir -p "$(dirname "$OUT")"

TMP="$(mktemp -d)"
KEEP_TMP="${KEEP_TMP:-0}"
cleanup() {
  if [[ "$KEEP_TMP" != "1" ]]; then
    rm -rf "$TMP"
  else
    echo "KEEP_TMP=1: leaving intermediate files in $TMP" >&2
  fi
}
trap cleanup EXIT

BEDGRAPH="$TMP/converted.bedGraph"
LIFTED="$TMP/lifted.bedGraph"
UNMAPPED="${OUT%.bw}.unmapped.bedGraph"
CLIPPED="$TMP/clipped.bedGraph"
SORTED="$TMP/sorted.bedGraph"
MERGED="$TMP/merged.bedGraph"

echo "Step 1/5: Converting wig -> bedGraph"
# Handles both variableStep and fixedStep wig blocks. Skips 'track' and
# 'browser' lines. Wig positions are 1-based; bedGraph is 0-based half-open.
awk 'BEGIN{OFS="\t"}
  /^track/ || /^browser/ { next }
  /^variableStep/ {
    chrom=""; span=1; mode="variable";
    for (i=1;i<=NF;i++) {
      split($i,a,"=");
      if (a[1]=="chrom") chrom=a[2];
      if (a[1]=="span")  span=a[2]+0;
    }
    next
  }
  /^fixedStep/ {
    chrom=""; start=0; step=1; span=1; mode="fixed";
    for (i=1;i<=NF;i++) {
      split($i,a,"=");
      if (a[1]=="chrom") chrom=a[2];
      if (a[1]=="start") start=a[2]+0;
      if (a[1]=="step")  step=a[2]+0;
      if (a[1]=="span")  span=a[2]+0;
    }
    pos=start;
    next
  }
  mode=="variable" {
    s=$1-1; e=s+span;
    print chrom, s, e, $2;
    next
  }
  mode=="fixed" {
    s=pos-1; e=s+span;
    print chrom, s, e, $1;
    pos+=step;
    next
  }
' "$IN" > "$BEDGRAPH"
echo "  -> $(wc -l < "$BEDGRAPH" | tr -d ' ') bedGraph rows"

echo "Step 2/5: Running liftOver"
if ! liftOver -bedPlus=4 -tab "$BEDGRAPH" "$CHAIN" "$LIFTED" "$UNMAPPED"; then
  echo "Error: liftOver failed for input: $IN" >&2
  exit 4
fi
if [[ -s "$UNMAPPED" ]]; then
  n_unmapped=$(grep -vc '^#' "$UNMAPPED" || true)
  echo "  Note: $n_unmapped intervals could not be lifted; see $UNMAPPED" >&2
else
  rm -f "$UNMAPPED"
fi
echo "  -> $(wc -l < "$LIFTED" | tr -d ' ') lifted rows"

echo "Step 3/5: Clipping to target chrom sizes"
awk -v OFS='\t' '
  FNR==NR { size[$1]=$2; next }
  ($1 in size) && $2>=0 && $2<size[$1] {
    e = ($3>size[$1]) ? size[$1] : $3;
    if (e>$2) print $1,$2,e,$4
  }
' "$SIZES" "$LIFTED" > "$CLIPPED"

echo "Step 4/5: Sorting and resolving overlaps"
LC_ALL=C sort -k1,1 -k2,2n "$CLIPPED" > "$SORTED"
# liftOver output is normally non-overlapping, but bedGraphToBigWig rejects
# any overlap; -d -1 merges only truly overlapping (not merely book-ended)
# intervals, averaging their values.
bedtools merge -i "$SORTED" -d -1 -c 4 -o mean > "$MERGED"

echo "Step 5/5: Converting bedGraph -> bigWig"
bedGraphToBigWig "$MERGED" "$SIZES" "$OUT"

echo "Done. Output written to: $OUT"
exit 0
