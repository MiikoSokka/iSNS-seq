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

INDIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/JohnUrban/ORC_02-nocontrol-kall-q01"   # input
OUTDIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/ORC"                # output
mkdir -p "$OUTDIR"

# If there are no .bed files, exit quietly
shopt -s nullglob
bed_files=("$INDIR"/*enhancedlocal_seed10468_summits.bed)
shopt -u nullglob
[ ${#bed_files[@]} -gt 0 ] || { echo "No .bed files found in $INDIR"; exit 0; }

# --------------------------- process ---------------------------

for file in "${bed_files[@]}"; do
  # Strip an optional .ranksorted.bed suffix; otherwise just drop .bed
  fname="$(basename "$file")"
  base="${fname%-enhancedlocal_seed10468_summits.bed}"

  printf 'Basename is "%s"\n' "$base"

  # Print cols 1,2,3,5; then sort by chr, then start (numeric)
  awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$5}' "$file" \
    | sort -k1,1 -k2,2n > "$OUTDIR/${base}.sorted.bed"
  echo "[ok] $OUTDIR/${base}.sorted.bed"
done
