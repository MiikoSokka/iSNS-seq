#!/usr/bin/env bash
set -euo pipefail

# --------------------------- setup ---------------------------

# Resolve project root (fallback to current dir if not in a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then
  :
else
  echo "Warning: not inside a git repo; using current directory as PROJECT_ROOT." >&2
  PROJECT_ROOT="$(pwd)"
fi

INDIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/JohnUrban/clusteredFORK"   # input
OUTDIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/FORK"                # output
mkdir -p "$OUTDIR"

# Recursively find all .bed files
found_any=false
while IFS= read -r file; do
  found_any=true

  fname="$(basename "$file")"
  base="${fname%.bed}"

  awk '!/^#/' "$file" | awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$5}' \
    | sort -k1,1 -k2,2n > "$OUTDIR/${base}.sorted.bed"

  echo "[ok] $OUTDIR/${base}.sorted.bed"
done < <(find "$INDIR" -type f -name '*.bed')

if [ "$found_any" = false ]; then
  echo "No .bed files found in $INDIR"
fi