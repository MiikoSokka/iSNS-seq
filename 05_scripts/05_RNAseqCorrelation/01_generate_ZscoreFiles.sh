#!/usr/bin/env bash
set -euo pipefail

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------

RNA_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/RNAseq"
SNS_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"
ANNO_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"

OUTDIR="$PROJECT_ROOT/03_results/RNAseqCorrelations"
mkdir -p "$OUTDIR"

# ------------------- Set tools -------------------
ZSCORER="$PROJECT_ROOT/05_scripts/tools/zscore_tsv.R"

# ------------------- Set filenames -------------------
RNA="${RNA_DIR}/GSE162197_EV1_WT_average.bedgraph"
GENES="${ANNO_DIR}/sacCer3.ensGene.mRNA.bed"

SNS1="${SNS_DIR}/tSNS_rep1_treat_pileup.bdg"
SNS2="${SNS_DIR}/tSNS_rep2_treat_pileup.bdg"
SNS3="${SNS_DIR}/iSNS_rep1_treat_pileup.bdg"
SNS4="${SNS_DIR}/iSNS_rep2_treat_pileup.bdg"

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="$OUTDIR"/run.log
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ------------------- Generate log2-Zscored signal bed7 files -------------------

for file in "${SNS1}" "${SNS2}" "${SNS3}" "${SNS4}" "${RNA}"; do

  filename=$(basename "$file")
  base="${filename%_treat_pileup.bdg}"
  base="${base%_average.bedgraph}"
  echo "Mapping $base"

  # Map the signals
  bedtools map -a "${GENES}" -b "${file}" -c 4 -o mean -null 0 \
  | Rscript "$ZSCORER" - | sort -k1,1 -k2,2n > "$OUTDIR"/"${base}"_ZscoredSignalOverGenes.bed

done