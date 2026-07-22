#!/usr/bin/env bash


# --------------------------- conda ---------------------------

# Activate conda env 'py27' without running `conda init`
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
  conda activate py27
else
  echo "ERROR: conda not found. Ensure Miniconda/Anaconda is installed and on PATH." >&2
  exit 1
fi

# Project root (fallback to CWD if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Set directories -------------------
GENOME_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/genomes"
ANNO_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"
SNS_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.5"
FORK_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/clusteredFORK/weightedCenters"
OK_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/OK_02_OEM_summits"
ORC_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/ORC/04-control-k1-q001"

OUTDIR="$PROJECT_ROOT/04_figures/sensitivity_and_recall/originsensestats"
mkdir -p "$OUTDIR"

# ------------------- Set filenames -------------------
GENOME="${GENOME_DIR}/sacCer3.chrom.sizes"
KNOWNS="${ANNO_DIR}/sacCer3_ARS_oridb_confirmed.midpoints.bed"
grep "chrM" "$GENOME" | awk -v OFS="\t" '{print $1, "1", $2}' > tmp.bed
CHRM=tmp.bed

FILES=(
  "${SNS_DIR}/tSNS_rep1_summits.bed"
  "${SNS_DIR}/tSNS_rep2_summits.bed"
  "${SNS_DIR}/iSNS_rep1_summits.bed"
  "${SNS_DIR}/iSNS_rep2_summits.bed"
  "${SNS_DIR}/tSNS_rep1_summits.shuffled.bed"
  "${FORK_DIR}/FORK.initiation-zone.weighted-center.median.bed"
  "${OK_DIR}/whitehouse-2013-okseq-wt-yeast-rep1-very-sensitive-local-pe-q2-fragcov-swOEM.ranksorted.bed"
  "${OK_DIR}/whitehouse-2013-okseq-wt-yeast-rep2-very-sensitive-local-pe-q2-fragcov-swOEM.ranksorted.bed"
  "${ORC_DIR}/belsky-2015-orc-async-rep1-enhancedlocal_seed10468_summits.bed.gz"  
  "${ORC_DIR}/belsky-2015-orc-async-rep2-enhancedlocal_seed10468_summits.bed.gz"
)

# ------------------- Set tools -------------------
CALCULATEMETRICS="$PROJECT_ROOT/05_scripts/tools/originsense.py"

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="$OUTDIR"/run.log
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ------------------- Run stats -------------------
# Cleanup temp files on exit
_tmpfiles=()
cleanup() { for t in "${_tmpfiles[@]:-}"; do [[ -e "$t" ]] && rm -f "$t"; done; }
trap cleanup EXIT

for file in "${FILES[@]}"; do
  [[ -s "$file" ]] || { echo "Skipping: $file not found or empty" >&2; continue; }

  label="$(basename "${file%.gz}" .bed)"

  echo ""
  echo "$label"
  echo "Number of peaks in file:"
  wc -l "$file"

  case "$label" in
    whitehouse-2013-okseq-wt-yeast-rep1-very-sensitive-local-pe-q2-fragcov-swOEM.ranksorted)   base="OK_rep1"   ;;
    whitehouse-2013-okseq-wt-yeast-rep2-very-sensitive-local-pe-q2-fragcov-swOEM.ranksorted)   base="OK_rep2"   ;;
    tSNS_rep1_summits)  base="tSNS_rep1"   ;;
    tSNS_rep2_summits)  base="tSNS_rep2"   ;;
    iSNS_rep1_summits)  base="iSNS_rep1"   ;;
    iSNS_rep2_summits)  base="iSNS_rep2"   ;;
    tSNS_rep1_summits.shuffled)  base="shuffle"   ;;
    belsky-2015-orc-async-rep1-enhancedlocal_seed10468_summits)  base="ORC_rep1"  ;;
    belsky-2015-orc-async-rep2-enhancedlocal_seed10468_summits)  base="ORC_rep2"  ;;
    FORK.initiation-zone.weighted-center.median)  base="FORK"  ;;
    *) echo "Warning: no rule for $label, skipping" >&2; continue ;;
  esac

  # macOS-friendly mktemp (the -t form works on macOS and Linux)
  tmp=$(mktemp -t overlapmetricsXXXXXX)
  _tmpfiles+=("$tmp")

  bedtools slop -b 500 -i "$file" -g "$GENOME" | sort -k5,5n | tail -390 | sort -k1,1 -k2,2n > "$tmp"

  sort -k1 "$GENOME" > tmp_sortedG.bed
  sortedGENOME=tmp_sortedG.bed

  "$CALCULATEMETRICS" \
  --knowns "$KNOWNS" \
  --peaks "$tmp" \
  --genome "$sortedGENOME" \
  > "${OUTDIR}/${base}.overlapstatistics.tsv"
done

# Collect the data in an aggregate file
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