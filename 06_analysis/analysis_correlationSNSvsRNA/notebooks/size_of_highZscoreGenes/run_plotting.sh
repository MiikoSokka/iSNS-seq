#!/usr/bin/env bash
set -euo pipefail

date

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------
OUTDIR="$PROJECT_ROOT/04_figures/correlation_SNS_RNAseq_byLength"
mkdir -p "$OUTDIR"

# ------------------- Set tools -------------------
PLOTTER="$PROJECT_ROOT/05_scripts/tools/plot_XvsY.R"

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="$OUTDIR"/run.log
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ------------------- Gather data and plot -------------------
resultTable="${OUTDIR}/regressionresults.tsv"

printf "sample\tsize\tintercept\tslope\tr_squared\tp_value\tspearman_rho\tspearman_p\tn\n" > "$resultTable"

find "$OUTDIR" -type f -name '*tsv' -print0 \
| while IFS= read -r -d '' tsv; do

  base=$(basename "$tsv" .tsv)
  string=${base#regressionResults_}
  sample="${string%%_vs_*}"
  size="size_${string##*_size_}"

  awk -v OFS="\t" -v sample="$sample" -v size="$size" 'NR > 1 { print sample, size, $2, $3, $4, $5, $6, $7 }' "$tsv" >> "$resultTable"

done

for sample in tSNS_rep1 tSNS_rep2 iSNS_rep1 iSNS_rep2; do

  printf "sizeClass\tslope\n" > temp

  awk -v OFS="\t" -v sample="${sample}" 'NR > 1 && $1 == sample { print $2, $4 }' "$resultTable" >> temp

  "$PLOTTER" -i temp -o "${OUTDIR}/${sample}.png"

done

rm temp 
echo "All done."






