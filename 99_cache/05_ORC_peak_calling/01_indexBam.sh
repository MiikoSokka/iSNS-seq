#!/usr/bin/env bash
# Map paired-end FASTQs listed in 01_config/samples.tsv with Bowtie2, sort & index BAMs.
# BAMs saved under 02_intermediate/bam_raw/, named by sample_name with "_raw" suffix.
# Always use sacCer3_spikeins index under $PROJECT_ROOT/00_raw/ref/sacCer3/indexes/.

set -euo pipefail

# --------------------------- setup ---------------------------

# Resolve project root (fallback to current dir if not in a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then
  :
else
  echo "Warning: not inside a git repo; using current directory as PROJECT_ROOT." >&2
  PROJECT_ROOT="$(pwd)"
fi

BAMDIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/ORC/bam"

find "$BAMDIR" -type f -name "*.bam" -print0 \
  | while IFS= read -r -d '' bam; do
      samtools index "$bam"
    done
say "\nDone.\n"
