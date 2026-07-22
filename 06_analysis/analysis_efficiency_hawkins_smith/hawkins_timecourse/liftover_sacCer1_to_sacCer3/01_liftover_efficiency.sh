#!/usr/bin/env bash
# Lifts efficiency_sacCer1.tsv (Chromosome, Position, Time-course_efficiency)
# from sacCer1 to sacCer3 coordinates and writes efficiency_sacCer3.tsv.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
IN_TSV="$SCRIPT_DIR/efficiency_sacCer1.tsv"
OUT_TSV="$SCRIPT_DIR/efficiency_sacCer3.tsv"
CHAIN="$SCRIPT_DIR/../../../../99_cache/sacCer1ToSacCer3.over.chain.gz"
LIFTOVER=liftOver

if [[ ! -f "$IN_TSV" ]]; then
  echo "Error: input file not found: $IN_TSV" >&2
  exit 1
fi
if [[ ! -f "$CHAIN" ]]; then
  echo "Error: chain file not found: $CHAIN" >&2
  exit 1
fi
if ! command -v "$LIFTOVER" >/dev/null 2>&1; then
  echo "Error: liftOver not found in PATH." >&2
  exit 1
fi

WORKDIR="$(mktemp -d)"
trap 'rm -rf "$WORKDIR"' EXIT

IN_BED="$WORKDIR/in.sacCer1.bed"
OUT_BED="$WORKDIR/out.sacCer3.bed"
UNMAPPED="$WORKDIR/unmapped.bed"

# sacCer1 tsv uses numeric chromosome names (e.g. "1"); sacCer1 bed/chain
# files use "chr1" naming. Convert Position (1-based) to a 1bp BED interval
# (0-based, half-open), carrying the efficiency value in the name column.
awk 'BEGIN{FS=OFS="\t"} {print "chr"$1, $2-1, $2, $3}' "$IN_TSV" > "$IN_BED"

"$LIFTOVER" "$IN_BED" "$CHAIN" "$OUT_BED" "$UNMAPPED"

N_IN=$(wc -l < "$IN_TSV")
N_OUT=$(wc -l < "$OUT_BED")
N_UNMAPPED=0
if [[ -s "$UNMAPPED" ]]; then
  N_UNMAPPED=$(grep -vc '^#' "$UNMAPPED" || true)
fi
echo "Lifted $N_OUT / $N_IN positions (unmapped: $N_UNMAPPED)" >&2

# sacCer3 bed/chain files use roman-numeral chromosome names (e.g. "chrI").
# Position is the 1-based coordinate, i.e. the BED end.
{
  printf 'Chromosome\tPosition\tTime-course_efficiency\n'
  awk 'BEGIN{FS=OFS="\t"} {print $1, $3, $4}' "$OUT_BED" | sort -k1,1 -k2,2n
} > "$OUT_TSV"

echo "Wrote $OUT_TSV" >&2
