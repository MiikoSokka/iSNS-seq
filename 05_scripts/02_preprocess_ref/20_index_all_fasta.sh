#!/usr/bin/env bash
set -euo pipefail

# Project root (fallback to cwd if not a git repo)
PROJECT_ROOT="${PROJECT_ROOT:-$(git rev-parse --show-toplevel 2>/dev/null || pwd)}"

GENOMEDIRS=(
  "$PROJECT_ROOT/00_raw/ref/sacCer1/genomes"
  "$PROJECT_ROOT/00_raw/ref/sacCer3/genomes"
)

command -v samtools >/dev/null 2>&1 || {
  echo "ERROR: samtools not found in PATH." >&2
  exit 1
}

for dir in "${GENOMEDIRS[@]}"; do
  [ -d "$dir" ] || { printf 'Skip (missing): %s\n' "$dir" >&2; continue; }

  # Null-delimited find to handle spaces/newlines in filenames
  while IFS= read -r -d '' file; do
    printf 'Indexing: %s\n' "$file"
    
    gunzip -c "$file" > "${file%.gz}"
    samtools faidx "${file%.gz}"

  done < <(find "$dir" -type f -name '*.fa.gz' -print0)
done
