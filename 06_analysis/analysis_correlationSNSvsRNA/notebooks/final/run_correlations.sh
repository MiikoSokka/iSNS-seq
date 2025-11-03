#!/usr/bin/env bash
set -euo pipefail

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------

RNA_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/RNAseq"
Z_DIR="$PROJECT_ROOT/03_results/RNAseqCorrelations"
ANNO_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"

OUTDIR="$PROJECT_ROOT/04_figures/correlation_SNS_RNAseq"
mkdir -p "$OUTDIR"

# ------------------- Set tools -------------------
PLOTTER="$PROJECT_ROOT/05_scripts/tools/regressionPlot.R"

# ------------------- Set filenames -------------------
GENES="${Z_DIR}/GSE162197_EV1_WT_ZscoredSignalOverGenes.bed"

SNS1="${Z_DIR}/tSNS_rep1_ZscoredSignalOverGenes.bed"
SNS2="${Z_DIR}/tSNS_rep2_ZscoredSignalOverGenes.bed"
SNS3="${Z_DIR}/iSNS_rep1_ZscoredSignalOverGenes.bed"
SNS4="${Z_DIR}/iSNS_rep2_ZscoredSignalOverGenes.bed"

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="$OUTDIR"/run.log
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ------------------- Run regression and plot -------------------
cut -f4,7 "${GENES}" > RNA
RNAfile=RNA

for file in "${SNS1}" "${SNS2}" "${SNS3}" "${SNS4}"; do

  SNSbase=$(basename "$file" _ZscoredSignalOverGenes.bed)
  echo "Running regression and plotting for $SNSbase"

  SAVEPATH="${OUTDIR}/plot_${SNSbase}"
  mkdir -p "${SAVEPATH}"

  cut -f4,7 "${file}" > "$SNSbase"
  SNSfile="$SNSbase"

  # Run regression model and plot
  "$PLOTTER" "$SNSfile" "$RNAfile" "${SAVEPATH}"

  rm "$SNSbase"
done

# ------------------- Gather data in one table -------------------
resultTable="${OUTDIR}/regressionresults_aggregate.tsv"
: > "$resultTable"   # truncate safely
round=1

while IFS= read -r -d '' tsv; do
  if (( round == 1 )); then
    cat "$tsv" >> "$resultTable"          # include header from first file
  else
    awk 'NR > 1' "$tsv" >> "$resultTable" # skip header for subsequent files
  fi
  ((round++))
done < <(find "$OUTDIR" -type f -name '*RNA.tsv' -print0)


rm RNA 

echo "All done."






