#!/usr/bin/env bash
set -euo pipefail

# This script is preparing the "peak set" that tSNS-seq recall-precision is tested against
# Combines tRNA, snoRNA, ncRNA, high mRNA genes

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------
Z_DIR="$PROJECT_ROOT/03_results/RNAseqCorrelations"
ANNO_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"
OUTDIR=.

# ------------------- Set filenames -------------------
pR1="${Z_DIR}/GSE162197_EV1_WT_ZscoredSignalOverGenes.bed"
R2="${ANNO_DIR}/sacCer3.ensGene.snoRNA.midpoints.bed"
R3="${ANNO_DIR}/sacCer3.ensGene.snRNA.midpoints.bed"
R4="${ANNO_DIR}/sacCer3.ensGene.tRNA.midpoints.bed"


# ------------------- Set tools -------------------
MIDPOINTER="$PROJECT_ROOT/05_scripts/tools/get_midpoints.sh"

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="$OUTDIR"/run.log
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ------------------- Filter Zscores > 2 for genes -------------------
awk -v OFS="\t" ' $7 >= 2 ' "$pR1" > genesWithZover2.bed

"$MIDPOINTER" genesWithZover2.bed
R1=genesWithZover2.midpoints.bed

cat "$R1" "$R2" "$R3" "$R4" | sort -k1,1 -k2,2n > genes.bed

