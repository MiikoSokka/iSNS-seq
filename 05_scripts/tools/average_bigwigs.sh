#!/usr/bin/env bash
set -euo pipefail

usage() {
  echo "Usage: $0 <binSize> </path/to/chrom.sizes> </path/to/output.bw> <bw1> <bw2> [bw3 ...]" >&2
  exit 1
}

if [[ $# -lt 5 ]]; then
  usage
fi

BINSIZE="$1"; shift
SIZES="$1"; shift
OUT="$1"; shift
BWFILES=("$@")

if [[ ${#BWFILES[@]} -lt 2 ]]; then
  echo "Error: need at least 2 bigwig files to average." >&2
  usage
fi

for f in "$SIZES" "${BWFILES[@]}"; do
  if [[ ! -s "$f" ]]; then
    echo "Error: input file not found or empty: $f" >&2
    exit 2
  fi
done

for tool in multiBigwigSummary bedGraphToBigWig awk sort; do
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

RAW="$TMP/raw.tab"
BEDGRAPH="$TMP/mean.bedGraph"
SORTED="$TMP/mean.sorted.bedGraph"

echo "Step 1/3: Binning ${#BWFILES[@]} bigwigs at ${BINSIZE}bp with multiBigwigSummary"
multiBigwigSummary bins \
  --bwfiles "${BWFILES[@]}" \
  --binSize "$BINSIZE" \
  -o "$TMP/matrix.npz" \
  --outRawCounts "$RAW" \
  --numberOfProcessors max

echo "Step 2/3: Averaging bins across replicates (equal weight, mean-skipping 'nan' bins)"
awk -v OFS='\t' 'NR==1{next} {
  n=0; sum=0; bad=0;
  for(i=4;i<=NF;i++){
    if ($i=="nan") { bad=1; break }
    sum+=$i; n++
  }
  if (!bad && n>0) print $1,$2,$3,sum/n
}' "$RAW" > "$BEDGRAPH"
echo "  -> $(wc -l < "$BEDGRAPH" | tr -d ' ') averaged bins"

echo "Step 3/3: Sorting and converting to bigWig"
LC_ALL=C sort -k1,1 -k2,2n "$BEDGRAPH" > "$SORTED"
bedGraphToBigWig "$SORTED" "$SIZES" "$OUT"

echo "Done. Output written to: $OUT"
exit 0
