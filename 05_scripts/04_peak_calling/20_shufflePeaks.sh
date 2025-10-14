#!/usr/bin/env bash
set -euo pipefail

# Find project root (if in git repo, otherwise use current directory)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then
  :
else
  echo "Warning: not inside a git repo; using current directory as PROJECT_ROOT." >&2
  PROJECT_ROOT="$(pwd)"
fi

GENOMEFILE="$PROJECT_ROOT/00_raw/ref/sacCer3/genomes/sacCer3.chrom.sizes"

# Make sure bedtools is available
command -v shuffleBed >/dev/null 2>&1 || {
  echo "Error: shuffleBed not found in PATH. Install bedtools first." >&2
  exit 1
}

# Recursively find all .bed files and shuffle them
find "$PROJECT_ROOT/03_results/peaks" -type f -name "*.bed" -print0 | while IFS= read -r -d '' bed; do
  # Skip already shuffled files
  if [[ "$bed" == *.shuffled.bed ]]; then
    echo "Skipping (already shuffled): $bed"
    continue
  fi

  out="${bed%.bed}.shuffled.bed"

  # Skip if output already exists
  if [[ -f "$out" ]]; then
    echo "Skipping: $out already exists."
    continue
  fi

  echo "Shuffling: $bed"
  shuffleBed -i "$bed" -g "$GENOMEFILE" | sort -k1,1 -k2,2n > "$out"
  echo "  → Saved as: $out"
done
