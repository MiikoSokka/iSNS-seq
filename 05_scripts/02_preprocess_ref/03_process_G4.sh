#!/usr/bin/env bash
set -euo pipefail

# Resolve project root (fallback to current dir if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then
  true
else
  echo "Warning: not inside a git repo; using current directory as PROJECT_ROOT." >&2
  PROJECT_ROOT="$(pwd)"
fi

INDIR="$PROJECT_ROOT/00_raw/ref/sacCer1/annotations/"
OUTDIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations/"

# Resolve script dir and liftover helper path (relative to this script)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIFTOVER_HELPER="$SCRIPT_DIR/../tools/liftover_sacCer1_to_sacCer3.sh"

# Basic checks
if [[ ! -d "$INDIR" ]]; then
  echo "Error: input directory not found: $INDIR" >&2
  exit 1
fi

mkdir -p "$OUTDIR"

if [[ ! -f "$LIFTOVER_HELPER" ]]; then
  echo "Error: liftover helper not found: $LIFTOVER_HELPER" >&2
  exit 2
fi

if [[ ! -x "$LIFTOVER_HELPER" ]]; then
  chmod +x "$LIFTOVER_HELPER" 2>/dev/null || true
fi

# Process the DatasetS1.TXT file

awk 'BEGIN {
  FS = OFS = "\t"
}

# Skip comments & blank lines
/^[[:space:]]*#/ { next }
NF == 0         { next }

# Map sacCer1 chrom names -> BED-style "chrN"
function chrmap(c,   n) {
  if (c ~ /^scer_chr[0-9][0-9]$/) {
    n = substr(c, 9)          # "01", "02", ...
    sub(/^0+/, "", n)         # drop leading zero -> "1", "2", ...
    if (n == "") n = "0"
    return "chr" n
  } else if (c == "scer_chrmt" || c == "scer_chrM") {
    return "chrM"
  }
  return c
}

{
  chrom  = chrmap($1)
  start  = $4                  # already 0-based
  end    = $5                  # half-open interval
  name   = $3                  # "g4_dna_motif"
  score  = 0
  strand = ($7 == "W" ? "+" : ($7 == "C" ? "-" : $7))

  if (chrom != "" && start <= end && end > 0)
    print chrom, start, end, name, score, strand
}' "$INDIR/G4/DatasetS1.TXT" > "$INDIR"/sacCer1_G4motifs.bed