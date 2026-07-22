#!/usr/bin/env bash
set -euo pipefail

# ------------------------- Set the project root -------------------------
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------------- Parameter grids -------------------------
methods=(iSNS tSNS)
quartiles=(1 2 3 4)

# ------------------------- Set directories -------------------------
RUN_DIR=$(pwd)
PEAK_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"
KNOWN_DIR="$PROJECT_ROOT/06_analysis/analysis_efficiency_hawkins_smith/hawkins_timecourse/efficiency_quartiles"
ANNOT_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"
OUTDIR="$PROJECT_ROOT/04_figures/eulerPlots/ORI_efficiency"
mkdir -p "$OUTDIR"

# ------------------------- Set filepaths -------------------------
FULL_RANGE_BED="$ANNOT_DIR/sacCer3_ARS_oridb_confirmed.bed"

# ------------------------- Optional: master run log -------------------------
MASTER_LOG="$PROJECT_ROOT/04_figures/eulerPlots/euler_batch_ORI_efficiency.run.log"
mkdir -p "$(dirname "$MASTER_LOG")"
{
  echo "== $(date) :: Starting Euler grid =="
  echo "PROJECT_ROOT: $PROJECT_ROOT"
  echo "PEAK_DIR:     $PEAK_DIR"
  echo "KNOWN_DIR:    $KNOWN_DIR"
} >> "$MASTER_LOG"

# ------------------------- Convert quartile midpoints back to full ARS ranges -------------------------
# The efficiency quartile files only carry ARS midpoints; join them back onto
# the confirmed ARS annotation (by name, col 4) to recover full start/end ranges.
for i in "${quartiles[@]}"; do
  midpointsFile="$KNOWN_DIR/sacCer3_ARS_oridb_confirmed_efficiency_Q${i}.midpoints.bed"
  fullRangeFile="$OUTDIR/sacCer3_ARS_oridb_confirmed_efficiency_Q${i}.fullrange.bed"

  if [[ ! -s "$midpointsFile" ]]; then
    echo "ERROR: Missing or empty quartile file: $midpointsFile" | tee -a "$MASTER_LOG" >&2
    continue
  fi

  awk 'BEGIN{OFS="\t"}
    FNR==NR{chrom[$4]=$1; start[$4]=$2; end[$4]=$3; next}
    {
      if ($4 in chrom) print chrom[$4], start[$4], end[$4], $4
      else print "WARNING: no full-range match for " $4 > "/dev/stderr"
    }' "$FULL_RANGE_BED" "$midpointsFile" > "$fullRangeFile"
done

# ------------------------- Iterate all combinations -------------------------
for m in "${methods[@]}"; do
  setA="$PEAK_DIR/${m}_rep1_peaks.narrowPeak"
  setB="$PEAK_DIR/${m}_rep2_peaks.narrowPeak"

  # sanity checks for peak files (warn but continue)
  for fpath in "$setA" "$setB"; do
    if [[ ! -s "$fpath" ]]; then
      echo "WARNING: Missing or empty peaks file: $fpath" | tee -a "$MASTER_LOG" >&2
    fi
  done

  for i in "${quartiles[@]}"; do
    KNOWN="$OUTDIR/sacCer3_ARS_oridb_confirmed_efficiency_Q${i}.fullrange.bed"

    OUTPREFIX="${OUTDIR}/euler_${m}_vs_ORI_efficiency_Q${i}"
    RUNLOG="${OUTPREFIX}.run.log"

    # brief header for this run
    {
      echo "---- $(date) :: ${m} vs ORI efficiency Q${i} ----"
      echo "setA:     $setA"
      echo "setB:     $setB"
      echo "KNOWN:    $KNOWN"
      echo "OUTDIR:   $OUTDIR"
      echo "OUTPREFIX:$OUTPREFIX"
    } | tee -a "$MASTER_LOG" >> "$RUNLOG"

    # existence check for KNOWN (fail fast for this combo)
    if [[ ! -s "$KNOWN" ]]; then
      echo "ERROR: Known annotation not found or empty: $KNOWN" | tee -a "$MASTER_LOG" "$RUNLOG" >&2
      continue
    fi

    # ------------------------- Run the R script -------------------------
    # Note: labels reflect the current method, feature, and efficiency quartile.
    {
      echo "Running Rscript..."
      Rscript "$PROJECT_ROOT/05_scripts/tools/euler_overlaps.R" \
        --setA "$setA" \
        --setB "$setB" \
        --setC "$KNOWN" \
        --labels "${m}1,${m}2,ORI_Q${i}" \
        --out-prefix "$OUTPREFIX"
      echo "Done: ${OUTPREFIX}"
    } 2>&1 | tee -a "$RUNLOG" >> "$MASTER_LOG"

  done
done

echo "== $(date) :: Finished Euler grid ==" >> "$MASTER_LOG"
