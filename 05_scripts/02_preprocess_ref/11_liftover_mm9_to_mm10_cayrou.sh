#!/usr/bin/env bash
set -euo pipefail

# Lifts all Cayrou et al. mm9 replication-timing wig tracks to mm10 and
# converts them to bigWig, using the ../tools/liftover_wig_to_bigwig.sh helper.

# Resolve project root (fallback to current dir if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then
  true
else
  echo "Warning: not inside a git repo; using current directory as PROJECT_ROOT." >&2
  PROJECT_ROOT="$(pwd)"
fi

INDIR="$PROJECT_ROOT/00_raw/ref/mm9/published/cayrou"
OUTDIR="$PROJECT_ROOT/00_raw/ref/mm10/published/cayrou_liftover"

# Resolve script dir and liftover helper path (relative to this script)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIFTOVER_HELPER="$SCRIPT_DIR/../tools/liftover_wig_to_bigwig.sh"

if [[ ! -d "$INDIR" ]]; then
  echo "Error: input directory not found: $INDIR" >&2
  exit 1
fi

if [[ ! -f "$LIFTOVER_HELPER" ]]; then
  echo "Error: liftover helper not found: $LIFTOVER_HELPER" >&2
  exit 2
fi
if [[ ! -x "$LIFTOVER_HELPER" ]]; then
  chmod +x "$LIFTOVER_HELPER" 2>/dev/null || true
fi

mkdir -p "$OUTDIR"

# Create 99_cache folder in project root and fetch the chain/sizes if needed
CACHE_DIR="${PROJECT_ROOT%/}/99_cache"
mkdir -p "$CACHE_DIR"

CHAIN_URL="https://hgdownload.soe.ucsc.edu/goldenPath/mm9/liftOver/mm9ToMm10.over.chain.gz"
CHAIN_PATH="$CACHE_DIR/mm9ToMm10.over.chain.gz"

SIZES_URL="https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes"
SIZES_PATH="$CACHE_DIR/mm10.chrom.sizes"

if [[ ! -s "$CHAIN_PATH" ]]; then
  echo "Downloading chain to $CHAIN_PATH"
  if ! curl -fL -o "$CHAIN_PATH" "$CHAIN_URL"; then
    rm -f "$CHAIN_PATH" 2>/dev/null || true
    echo "Error: failed to download chain file from $CHAIN_URL" >&2
    exit 3
  fi
else
  echo "Using existing chain file: $CHAIN_PATH"
fi

if [[ ! -s "$SIZES_PATH" ]]; then
  echo "Downloading mm10 chrom.sizes to $SIZES_PATH"
  if ! curl -fL -o "$SIZES_PATH" "$SIZES_URL"; then
    rm -f "$SIZES_PATH" 2>/dev/null || true
    echo "Error: failed to download chrom.sizes from $SIZES_URL" >&2
    exit 4
  fi
else
  echo "Using existing chrom.sizes file: $SIZES_PATH"
fi

shopt -s nullglob
WIG_FILES=("$INDIR"/*.wig)
shopt -u nullglob

if [[ ${#WIG_FILES[@]} -eq 0 ]]; then
  echo "No .wig files found in: $INDIR" >&2
  exit 0
fi

success_count=0
fail_count=0
skip_count=0
failed_files=()

echo "Found ${#WIG_FILES[@]} .wig files in $INDIR"

for wig in "${WIG_FILES[@]}"; do
  base="$(basename "$wig" .wig)"
  OUT="$OUTDIR/${base}.mm10.bw"

  echo "----------------------------------------"

  if [[ -s "$OUT" ]]; then
    echo "Skipping (output already exists): $OUT"
    ((skip_count++))
    continue
  fi

  echo "Lifting: $(basename "$wig") (mm9 -> mm10)"
  if "$LIFTOVER_HELPER" "$wig" "$CHAIN_PATH" "$SIZES_PATH" "$OUT"; then
    echo "SUCCESS: liftover + bigWig conversion completed."
    echo "  Output: $OUT"
    ((success_count++))
  else
    echo "ERROR: liftover/conversion failed for $wig" >&2
    failed_files+=("$base")
    ((fail_count++))
  fi
done

echo "----------------------------------------"
echo "Done. Summary:"
echo "  Successes: $success_count"
echo "  Skipped:   $skip_count"
echo "  Failures:  $fail_count"

if [[ $fail_count -gt 0 ]]; then
  echo "Failed files:"
  for f in "${failed_files[@]}"; do
    echo "  - $f"
  done
  exit 5
fi

exit 0
