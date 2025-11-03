#!/usr/bin/env bash
set -euo pipefail

# ------------------------- Set the project root -------------------------
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------------- Parameter grids -------------------------
methods=(iSNS tSNS)

# ------------------------- Set directories -------------------------
RUN_DIR=$(pwd)
PEAK_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"
KNOWN_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"
OUTDIR="$RUN_DIR/ORI_eulerplots_midpoints1000"
mkdir -p "$OUTDIR"

# ------------------------- Set filepaths -------------------------
KNOWN="$KNOWN_DIR"/sacCer3_ARS_oridb_confirmed.midpoints.bed

# ------------------------- Optional: master run log -------------------------
MASTER_LOG="$PROJECT_ROOT/04_figures/eulerPlots/euler_batch_ORI.run.log"
mkdir -p "$(dirname "$MASTER_LOG")"
{
  echo "== $(date) :: Starting Euler grid =="
  echo "PROJECT_ROOT: $PROJECT_ROOT"
  echo "PEAK_DIR:     $PEAK_DIR"
  echo "KNOWN_DIR:    $KNOWN_DIR"
} >> "$MASTER_LOG"

# ------------------------- Iterate all combinations -------------------------
for m in "${methods[@]}"; do
  setA="$PEAK_DIR/${m}_rep1_summits.bed"
  setB="$PEAK_DIR/${m}_rep2_summits.bed"

  # Extend ranges
  SIZES="$PROJECT_ROOT/00_raw/ref/sacCer3/genomes/sacCer3.chrom.sizes"
  slopBed -i "$setA" -g "$SIZES" -b 1000 > tempA
  slopBed -i "$setB" -g "$SIZES" -b 1000 > tempB

  # sanity checks for peak files (warn but continue)
  for fpath in "$setA" "$setB"; do
    if [[ ! -s "$fpath" ]]; then
      echo "WARNING: Missing or empty peaks file: $fpath" | tee -a "$MASTER_LOG" >&2
    fi
  done

  OUTPREFIX="${OUTDIR}/euler_${m}_vs_ORI"
  RUNLOG="${OUTPREFIX}.run.log"

  # brief header for this run
  {
    echo "---- $(date) :: ${m} vs ORI ----"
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
  # Note: labels reflect the current method and feature.
  {
    echo "Running Rscript..."
    Rscript "$PROJECT_ROOT/05_scripts/tools/euler_overlaps.R" \
      --setA tempA \
      --setB tempB \
      --setC "$KNOWN" \
      --labels "${m}1,${m}2,ORI" \
      --out-prefix "$OUTPREFIX"
    echo "Done: ${OUTPREFIX}"
  } 2>&1 | tee -a "$RUNLOG" >> "$MASTER_LOG"

done
rm temp*

echo "== $(date) :: Finished Euler grid ==" >> "$MASTER_LOG"