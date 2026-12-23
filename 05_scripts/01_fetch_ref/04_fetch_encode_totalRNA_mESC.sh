#!/usr/bin/env bash
set -euo pipefail

# Fetches ENCODE total RNA-seq (rRNA-depleted, NOT poly-A selected) bigwigs
# for mouse ES-E14 cells (ENCSR000CWC; same 129/Ola E14 lineage as the
# E14TG2a cells used for RIAN-seq elsewhere in this project). mm10-aligned,
# strand-specific, 2 biological replicates, "unique reads" and "all reads"
# signal for each strand (8 files total).

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

TARGET_DIR="$PROJECT_ROOT/00_raw/ref/mm10/published/encode_totalRNA_mESC"
mkdir -p "$TARGET_DIR"

# accession:descriptive-name pairs (current ENCODE4 default-analysis files
# for ENCSR000CWC, mm10)
FILES=(
  "ENCFF968GGL:rep1_unique_plus"
  "ENCFF282TOX:rep1_unique_minus"
  "ENCFF566AAM:rep1_all_plus"
  "ENCFF214DQB:rep1_all_minus"
  "ENCFF907JEV:rep2_unique_plus"
  "ENCFF373ZMQ:rep2_unique_minus"
  "ENCFF082OYG:rep2_all_plus"
  "ENCFF659ODI:rep2_all_minus"
)

SCRIPT="$0"
RUNLOG="$TARGET_DIR/fetch.log"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

for pair in "${FILES[@]}"; do
  ACC="${pair%%:*}"
  DESC="${pair##*:}"
  OUT="$TARGET_DIR/${ACC}_${DESC}.bigWig"

  if [[ -s "$OUT" ]]; then
    echo "Skipping: $OUT already exists."
    continue
  fi

  echo "Downloading $ACC ($DESC)..."
  # Download to .part with resume, so an interrupted file is never mistaken
  # for a finished one, and a rerun continues where it stopped.
  curl -fL -C - --retry 5 --retry-all-errors --retry-delay 10 -o "$OUT.part" \
    "https://www.encodeproject.org/files/${ACC}/@@download/${ACC}.bigWig"
  mv "$OUT.part" "$OUT"
done

echo "Done. Files in: $TARGET_DIR"
