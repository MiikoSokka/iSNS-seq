#!/usr/bin/env bash


# --------------------------- conda ---------------------------

# Activate conda env without running `conda init`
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
  conda activate sns-seq
else
  echo "ERROR: conda not found. Ensure Miniconda/Anaconda is installed and on PATH." >&2
  exit 1
fi

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------
GENOME_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/genomes"
Z_DIR="$PROJECT_ROOT/03_results/RNAseqCorrelations"
ANNO_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"
SNS_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"

OUTDIR="$PROJECT_ROOT/04_figures/sensitivity_and_recall_highlyExpressingGenes/originsensestats_py3"
mkdir -p "$OUTDIR"

# ------------------- Set filenames -------------------
GENOME="${GENOME_DIR}/sacCer3.chrom.sizes"
KNOWNS="${ANNO_DIR}/sacCer3_ARS_oridb_confirmed.bed"
preR1="${Z_DIR}/GSE162197_EV1_WT_ZscoredSignalOverGenes.bed"
R2="${ANNO_DIR}/sacCer3.ensGene.snoRNA.bed"
R3="${ANNO_DIR}/sacCer3.ensGene.tRNA.bed"
FILES=(
  "${SNS_DIR}/tSNS_rep1_summits.bed"
  "${SNS_DIR}/tSNS_rep2_summits.bed"
  "${SNS_DIR}/iSNS_rep1_summits.bed"
  "${SNS_DIR}/iSNS_rep2_summits.bed"
  "${SNS_DIR}/tSNS_rep1_summits.shuffled.bed"
)

# ------------------- Set tools -------------------
MIDPOINTER="$PROJECT_ROOT/05_scripts/tools/get_midpoints.sh"
CALCULATEMETRICS="$PROJECT_ROOT/05_scripts/tools/originsense_py3.py"

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="$OUTDIR"/run.log
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ------------------- Filter Zscores > 2 for genes -------------------
awk -v OFS="\t" ' $7 >= 2 ' "$preR1" > genesWithZover2.bed

"$MIDPOINTER" genesWithZover2.bed
R1=genesWithZover2.midpoints.bed

# ------------------- Combine all highly expressing gene midpoints -------------------
cat "$R1" "$R2" "$R3" | sort -k1,1 -k2,2n | cut -f1-3 > allHighlyExpressingGenes.bed

# ------------------- Run stats -------------------
for file in "${FILES[@]}"; do
  base=$(basename "${file}" .bed)
  echo "$base"

  bedtools slop -b 500 -i "$file" -g "$GENOME" | sort -k1,1 -k2,2n > "tmp_${base}".bed

  sort -k1 "$GENOME" > tmp_sortedG.bed
  sortedGENOME=tmp_sortedG.bed

  "$CALCULATEMETRICS" \
  --knowns allHighlyExpressingGenes.bed \
  --peaks "tmp_${base}".bed \
  --genome "$sortedGENOME" \
  > "${OUTDIR}/${base}.overlapstatistics.tsv"
done

# ------------------- Collect the data in an aggregate file -------------------
agg="${OUTDIR}/aggregateStatistics.tsv"
count=0

find "${OUTDIR}" -type f -name "*.overlapstatistics.tsv" -print0 |
while IFS= read -r -d '' file; do
  base=$(basename "$file" .overlapstatistics.tsv)

  if (( count == 0 )); then
    # Initialize aggregate with header + first two columns from the first file
    awk -v OFS='\t' '
      BEGIN { print "statistic","model" } 
      { print $1, $2 }
    ' "$file" > "$agg"
  fi

  # Add a new column: header = sample name, values = 3rd column from current file
  tmp=$(mktemp)
  awk -v base="$base" -v OFS='\t' '
    BEGIN { print base } 
    { print $3 }
  ' "$file" | paste "$agg" - > "$tmp"
  mv "$tmp" "$agg"

  ((count++))
done
