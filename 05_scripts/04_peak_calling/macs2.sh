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

BAMDIR="$PROJECT_ROOT/02_intermediate/bam_dedup"
GSIZE=12e6
QVALUE=0.5
OUTDIR="$PROJECT_ROOT/03_results/peaks/macs2_q$QVALUE"
mkdir -p "$OUTDIR"

# --------------------------- conda ---------------------------

# --- disable nounset just around activation ---
set +u

# Activate conda env 'sns-seq' without running `conda init`
if ! command -v conda >/dev/null 2>&1; then
  # Try common install locations; adjust if your install lives elsewhere
  if [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]; then
    # shellcheck disable=SC1091
    source "$HOME/miniconda3/etc/profile.d/conda.sh"
  elif [ -f "$HOME/anaconda3/etc/profile.d/conda.sh" ]; then
    # shellcheck disable=SC1091
    source "$HOME/anaconda3/etc/profile.d/conda.sh"
  fi
fi

# Fallback: hook if conda is on PATH but not initialized for non-interactive shells
if command -v conda >/dev/null 2>&1; then
  eval "$(conda shell.bash hook)"
  conda activate macs2
else
  echo "ERROR: conda not found. Ensure Miniconda/Anaconda is installed and on PATH." >&2
  exit 1
fi

# Verify macs2 is available in this env
if ! command -v macs2 >/dev/null 2>&1; then
  echo "ERROR: macs2 not found in conda env 'sns-seq'." >&2
  exit 1
fi

set -u

# --------------------------- run macs2 ---------------------------

find "$BAMDIR" -type f -name '*_raw.dedup.bam' -print0 \
| while IFS= read -r -d '' bam; do
  base="$(basename "${bam%_raw.dedup.bam}")"
  echo "[${base}]"

  samtools view -b "$bam" \
  -o temp.bam \
  -h \
  $(samtools idxstats "$bam" | cut -f1 | grep -v -E '^(chrM|SNSmimic|BKGmimic\*)$')

  macs2 callpeak \
    -t temp.bam \
    --outdir "$OUTDIR" \
    -f BAMPE \
    --mfold 2 100 \
    -n "$base" \
    --gsize "$GSIZE" \
    -q "$QVALUE"
  done
  
  rm temp.bam

