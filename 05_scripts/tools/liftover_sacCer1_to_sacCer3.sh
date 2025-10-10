#!/usr/bin/env bash
set -euo pipefail

usage() {
  echo "Usage: $0 /path/to/input.sacCer1.bed /path/to/destination_dir" >&2
  exit 1
}

if [[ $# -ne 2 ]]; then
  usage
fi

IN="$1"
DEST_DIR="$2"

# basic checks
if [[ ! -f "$IN" ]]; then
  echo "Error: input file not found: $IN" >&2
  exit 2
fi

inbase="$(basename "$IN")"
if [[ "$inbase" != *sacCer1* ]]; then
  echo "Error: input filename must contain 'sacCer1' (e.g. sample.sacCer1.bed)." >&2
  exit 3
fi

# ensure destination dir exists
mkdir -p "$DEST_DIR"

# construct output filename by replacing sacCer1 -> sacCer3 in basename
outbase="${inbase//sacCer1/sacCer3}"
OUT="${DEST_DIR%/}/$outbase"

# Determine project root (git root if available, else current dir)
if git rev-parse --show-toplevel >/dev/null 2>&1; then
  PROJECT_ROOT="$(git rev-parse --show-toplevel)"
else
  PROJECT_ROOT="$(pwd)"
fi

# Create 99_cache folder in project root
CACHE_DIR="${PROJECT_ROOT%/}/99_cache"
mkdir -p "$CACHE_DIR"

# Fixed chain URL and name (as requested)
CHAIN_URL="https://hgdownload.soe.ucsc.edu/goldenPath/sacCer1/liftOver/sacCer1ToSacCer3.over.chain.gz"
CHAIN_NAME="sacCer1ToSacCer3.over.chain.gz"
CHAIN_PATH="${CACHE_DIR%/}/$CHAIN_NAME"

# check liftOver is available
if ! command -v liftOver >/dev/null 2>&1; then
  echo "Error: liftOver not found in PATH. Please install UCSC liftOver (or make sure it's in PATH)." >&2
  exit 4
fi

# Fetch chain if missing or zero-sized
if [[ ! -s "$CHAIN_PATH" ]]; then
  echo "Downloading chain to $CHAIN_PATH"
  if ! curl -fL -o "$CHAIN_PATH" "$CHAIN_URL"; then
    rm -f "$CHAIN_PATH" 2>/dev/null || true
    echo "Error: failed to download chain file from $CHAIN_URL" >&2
    exit 5
  fi
else
  echo "Using existing chain file: $CHAIN_PATH"
fi

UNMAP="${OUT}.unmap"
echo "Lifting coordinates: $IN -> $OUT"
if ! liftOver "$IN" "$CHAIN_PATH" "$OUT" "$UNMAP"; then
  echo "Error: liftOver failed for input: $IN" >&2
  # leave UNMAP for inspection (if created)
  exit 6
fi

# Sort result in-place if non-empty
if [[ -s "$OUT" ]]; then
  sort -k1,1 -k2,2n "$OUT" -o "$OUT"
fi

# Report unmapped if present (do not delete)
if [[ -s "$UNMAP" ]]; then
  echo "Note: Unmapped features written to: $UNMAP" >&2
else
  # remove empty unmap file if created but empty
  [[ -f "$UNMAP" ]] && rm -f "$UNMAP"
fi

echo "Done. Output written to: $OUT"
exit 0
