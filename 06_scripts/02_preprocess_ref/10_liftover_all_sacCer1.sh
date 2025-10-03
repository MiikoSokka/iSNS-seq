#!/usr/bin/env bash
set -euo pipefail

# Batch liftover all sacCer1 .bed files under INDIR -> OUTDIR using the
# ../tools/liftover_sacCer1_to_sacCer3.sh helper.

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

# Collect .bed files (non-recursive). For recursive, use find.
shopt -s nullglob
BED_FILES=("$INDIR"/*.bed)
shopt -u nullglob

if [[ ${#BED_FILES[@]} -eq 0 ]]; then
  echo "No .bed files found in: $INDIR" >&2
  exit 0
fi

success_count=0
fail_count=0
failed_files=()

echo "Found ${#BED_FILES[@]} .bed files in $INDIR"

for bed in "${BED_FILES[@]}"; do
  base="$(basename "$bed")"

  # Skip files that do not contain sacCer1 in filename
  if [[ "$base" != *sacCer1* ]]; then
    echo "Skipping (no 'sacCer1' in filename): $base"
    continue
  fi

  echo "----------------------------------------"
  echo "Processing: $base"

  # Call liftover helper with input file and destination directory
  if "$LIFTOVER_HELPER" "$bed" "$OUTDIR"; then
    echo "SUCCESS: liftover completed for $base"
    ((success_count++))
  else
    echo "ERROR: liftover failed for $base" >&2
    failed_files+=("$base")
    ((fail_count++))
    # continue to next file
  fi
done

echo "----------------------------------------"
echo "Done. Summary:"
echo "  Total attempted: $((success_count + fail_count))"
echo "  Successes:       $success_count"
echo "  Failures:        $fail_count"

if [[ $fail_count -gt 0 ]]; then
  echo "Failed files:"
  for f in "${failed_files[@]}"; do
    echo "  - $f"
  done
  exit 3
fi

exit 0
