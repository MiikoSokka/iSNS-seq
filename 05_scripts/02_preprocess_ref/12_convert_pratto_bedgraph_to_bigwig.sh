#!/usr/bin/env bash
set -euo pipefail

# Converts the Pratto et al. (GSE148327) OriSSDS_Peaks bedgraphs (5 WT
# replicates, 00_raw/ref/mm10/published/pratto/*.OriSSDS_Peaks.bedgraph.gz)
# to bigWig.
#
# The peak bedgraphs only cover ~2k-11k sparse intervals genome-wide; a
# bigwig built from just those intervals would be "no data" (NaN) everywhere
# else, which most downstream tools (multiBigwigSummary, bigwigAverage with
# --skipNAs, etc.) treat as missing rather than zero. To avoid that, gaps
# between peaks are explicitly filled with 0 (via bedtools complement)
# before writing the bigWig, so every base has a real value, same as a
# continuous coverage track.

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

INDIR="$PROJECT_ROOT/00_raw/ref/mm10/published/pratto"
OUTDIR="$INDIR/peaks_bigwig"
GENOMEFILE="$PROJECT_ROOT/00_raw/ref/mm10/genomes/mm10.chrom.sizes"

mkdir -p "$OUTDIR"

for tool in bedGraphToBigWig bedtools; do
  command -v "$tool" >/dev/null 2>&1 || {
    echo "Error: $tool not found in PATH." >&2
    exit 1
  }
done
[[ -s "$GENOMEFILE" ]] || { echo "Missing: $GENOMEFILE" >&2; exit 1; }

shopt -s nullglob
BG_FILES=("$INDIR"/*.OriSSDS_Peaks.bedgraph.gz)
shopt -u nullglob

if [[ ${#BG_FILES[@]} -eq 0 ]]; then
  echo "No *.OriSSDS_Peaks.bedgraph.gz files found in: $INDIR" >&2
  exit 0
fi

echo "Found ${#BG_FILES[@]} pratto peaks bedgraphs in $INDIR"

for bg in "${BG_FILES[@]}"; do
  base="$(basename "$bg" .bedgraph.gz)"
  OUT="$OUTDIR/${base}.bw"

  if [[ -s "$OUT" ]]; then
    echo "Skipping: $OUT already exists."
    continue
  fi

  echo "Converting: $(basename "$bg")"
  TMP="$(mktemp -d)"
  trap 'rm -rf "$TMP"' RETURN

  gzip -dc "$bg" | LC_ALL=C sort -k1,1 -k2,2n > "$TMP/sorted.bedGraph"
  # Clip to chrom sizes (peaks called against a possibly slightly different
  # mm10 build could otherwise fall outside the UCSC chrom.sizes bounds).
  awk -v OFS='\t' '
    FNR==NR { size[$1]=$2; next }
    ($1 in size) && $2>=0 && $2<size[$1] {
      e = ($3>size[$1]) ? size[$1] : $3;
      if (e>$2) print $1,$2,e,$4
    }
  ' "$GENOMEFILE" "$TMP/sorted.bedGraph" > "$TMP/clipped.bedGraph"

  # A handful of called peaks overlap by a few bp; bedGraphToBigWig rejects
  # any overlap, so collapse only truly-overlapping intervals (-d -1),
  # keeping the stronger (max) peak score.
  bedtools merge -i "$TMP/clipped.bedGraph" -d -1 -c 4 -o max > "$TMP/merged.bedGraph"

  # Zero-fill the gaps between peaks so the bigwig has a defined value
  # (0) everywhere, not just within called peaks. bedtools complement
  # requires -i sorted in the exact chrom order of -g, not lexicographic.
  bedtools sort -i "$TMP/merged.bedGraph" -g "$GENOMEFILE" > "$TMP/merged.gsorted.bedGraph"
  bedtools complement -i "$TMP/merged.gsorted.bedGraph" -g "$GENOMEFILE" \
    | awk -v OFS='\t' '{print $1,$2,$3,0}' > "$TMP/gaps.bedGraph"
  cat "$TMP/merged.bedGraph" "$TMP/gaps.bedGraph" | LC_ALL=C sort -k1,1 -k2,2n > "$TMP/zerofilled.bedGraph"

  bedGraphToBigWig "$TMP/zerofilled.bedGraph" "$GENOMEFILE" "$OUT"
  rm -rf "$TMP"
  trap - RETURN
  echo "  -> Saved as: $OUT"
done

echo "Done. Converted bigwigs in: $OUTDIR"
