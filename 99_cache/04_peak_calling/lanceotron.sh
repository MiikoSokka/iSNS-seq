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

BWDIR="$PROJECT_ROOT/03_results/tracks"
GSIZE=12e6
THRESHOLD=1.5
CUTOFF=0.1        # Value between 0 and 1 for lanceotron peak score cutoffto report in output fulie
WINDOW=400     # window size for rolling mean to use for selecting candidate peaks; default=400
OUTDIR="$PROJECT_ROOT"/03_results/peaks/lanceotron_T"$THRESHOLD"_C"$CUTOFF"_W"$WINDOW"
mkdir -p "$OUTDIR"

# --------------------------- conda ---------------------------

# Activate conda env 'lanceotron' without running `conda init`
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
  conda activate lanceotron
else
  echo "ERROR: conda not found. Ensure Miniconda/Anaconda is installed and on PATH." >&2
  exit 1
fi

# Verify lanceotron is available in this env
if ! command -v lanceotron >/dev/null 2>&1; then
  echo "ERROR: lanceotron not found in conda env 'lanceotron'." >&2
  exit 1
fi

# --------------------------- run lanceotron ---------------------------

find "$BWDIR" -type f -name '*_raw.dedup.bigwig' -print0 \
| while IFS= read -r -d '' bigwig; do
  base="$(basename "${bigwig%_raw.dedup.bigwig}")"
  echo "[${base}]"
  lanceotron callPeaks "$bigwig" \
    --cutoff "$CUTOFF" \
    --format "Bed" \
    --threshold "$THRESHOLD" \
    --window "$WINDOW" \
    --skipheader \
    --folder "$OUTDIR"
  lanceotron scoreBed "$bigwig" \
    --bed "$OUTDIR"/"$base"_raw_L-tron.bed \
    --folder "$OUTDIR" \
    --skipheader
  cut -f1-4 "$OUTDIR"/"$base"_raw_L-tron.bed > "$OUTDIR"/"$base".bed
  done