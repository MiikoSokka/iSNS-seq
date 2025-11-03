#!/usr/bin/env bash
set -euo pipefail

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------

RNA_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/RNAseq"
SNS_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"
Z_DIR="$PROJECT_ROOT/03_results/RNAseqCorrelations"

OUTDIR="$PROJECT_ROOT/03_results/RNAseqCorrelations/split"
mkdir -p "$OUTDIR"

# ------------------- Set tools -------------------
SPLITTER="$PROJECT_ROOT/05_scripts/tools/split_bed_by_size_classes.py"

# ------------------- Set filenames -------------------
GENES="${Z_DIR}/GSE162197_EV1_WT_ZscoredSignalOverGenes.bed"

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="$OUTDIR"/run.log
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ------------------- Split the genes by size -------------------
"$SPLITTER" "$GENES" -o "$OUTDIR"