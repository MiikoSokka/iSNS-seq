#!/usr/bin/env bash
set -euo pipefail

# Project root (fallback to cwd if not a git repo)
PROJECT_ROOT="${PROJECT_ROOT:-$(git rev-parse --show-toplevel 2>/dev/null || pwd)}"

GENOMEDIRS=(
  "$PROJECT_ROOT/00_raw/ref/sacCer1/genomes"
  "$PROJECT_ROOT/00_raw/ref/sacCer3/genomes"
  "$PROJECT_ROOT/00_raw/ref/mm10/genomes"   # mm10.fa.fai; mm10.chrom.sizes comes from UCSC (05_fetch_manual_downloads.sh)
)

command -v samtools >/dev/null 2>&1 || {
  echo "ERROR: samtools not found in PATH." >&2
  exit 1
}

for dir in "${GENOMEDIRS[@]}"; do
  [ -d "$dir" ] || { printf 'Skip (missing): %s\n' "$dir" >&2; continue; }

  # Handle *.fa.gz (common case in your tree)
  while IFS= read -r -d '' gz; do
    fa="${gz%.gz}"               # uncompressed path (e.g., genome.fa)
    fai="${fa}.fai"              # samtools index
    sizes="${fa%.fa}.chrom.sizes"  # genome.chrom.sizes next to FASTA

    printf 'Found: %s\n' "$gz"

    # Ensure uncompressed .fa exists if we need to (samtools faidx works best on plain FASTA)
    if [[ ! -e "$fa" ]]; then
      printf '  → Decompressing to: %s\n' "$fa"
      gunzip -c "$gz" > "$fa"
    else
      printf '  ✓ Reusing existing FASTA: %s\n' "$fa"
    fi

    # Index if missing
    if [[ ! -e "$fai" ]]; then
      printf '  → Indexing: %s\n' "$fa"
      samtools faidx "$fa"
    else
      printf '  ✓ Index exists: %s\n' "$fai"
    fi

    # Create chrom.sizes if missing (derived from .fai)
    if [[ ! -e "$sizes" ]]; then
      printf '  → Writing chrom.sizes: %s\n' "$sizes"
      cut -f1,2 "$fai" > "$sizes"
    else
      printf '  ✓ chrom.sizes exists: %s\n' "$sizes"
    fi
  done < <(find "$dir" -type f -name '*.fa.gz' -print0)

  # Also support plain *.fa that might already be present
  while IFS= read -r -d '' fa; do
    fai="${fa}.fai"
    sizes="${fa%.fa}.chrom.sizes"

    printf 'Found: %s\n' "$fa"

    if [[ ! -e "$fai" ]]; then
      printf '  → Indexing: %s\n' "$fa"
      samtools faidx "$fa"
    else
      printf '  ✓ Index exists: %s\n' "$fai"
    fi

    if [[ ! -e "$sizes" ]]; then
      printf '  → Writing chrom.sizes: %s\n' "$sizes"
      cut -f1,2 "$fai" > "$sizes"
    else
      printf '  ✓ chrom.sizes exists: %s\n' "$sizes"
    fi
  done < <(find "$dir" -type f -name '*.fa' -print0)

done
