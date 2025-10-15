#!/usr/bin/env bash
set -euo pipefail

# Find project root (if in git repo, otherwise use current directory)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then
  :
else
  echo "Warning: not inside a git repo; using current directory as PROJECT_ROOT." >&2
  PROJECT_ROOT="$(pwd)"
fi

TARGETDIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"

find "$TARGETDIR" -type f -name "*.bed" ! -name "*midpoints.bed" -print0 | while IFS= read -r -d '' bed; do
  out="${bed%.bed}.midpoints.bed"
  if [[ -f "$out" ]]; then
    echo "Skipping: midpoint file already exists -> $out"
    continue
  fi
  echo "Processing: $bed"
  ../tools/get_midpoints.sh "$bed"
done
