#!/usr/bin/env bash
set -euo pipefail

# Fetches the mm10 tRNA gene annotations (UCSC "tRNAs" track, sourced from
# GtRNAdb / tRNAscan-SE: https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/tRNAs.txt.gz)
# and converts them to a clean, sorted BED6 file.
#
# UCSC table columns: bin, chrom, chromStart, chromEnd, name, score, strand,
# aa (amino acid), ac (anticodon), intron, trnaScore, genomeUrl, trnaUrl.
# Only the standard BED6 columns (chrom, start, end, name, score, strand) are
# kept - name already encodes the amino acid/anticodon (e.g.
# "chr1.tRNA1555-GluTTC" = Glu, anticodon TTC).

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

OUTDIR="$PROJECT_ROOT/00_raw/ref/mm10/annotations"
OUT="$OUTDIR/mm10-tRNA-genes.bed"
TABLE_URL="https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/tRNAs.txt.gz"

mkdir -p "$OUTDIR"

if [[ -s "$OUT" ]]; then
  echo "Skipping: $OUT already exists."
  exit 0
fi

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

echo "Downloading UCSC mm10 tRNAs table..."
curl -fL -o "$TMP/tRNAs.txt.gz" "$TABLE_URL"

echo "Converting to BED6..."
gunzip -c "$TMP/tRNAs.txt.gz" \
  | awk -v OFS='\t' '{print $2, $3, $4, $5, $6, $7}' \
  | LC_ALL=C sort -k1,1 -k2,2n \
  > "$OUT"

echo "Done. $(wc -l < "$OUT" | tr -d ' ') tRNA genes written to: $OUT"
