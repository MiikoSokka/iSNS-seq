#!/usr/bin/env bash
set -euo pipefail


# Set the project root
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# Set directory paths
RUN_DIR=$(pwd)
PEAK_DIR="$PROJECT_ROOT/03_results/peaks/macs3_q0.05"
ANNO_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations"

# Set file paths
RUN_FILE="${RUN_DIR}/generate_heatmaps_referencepoint.sh"
GENOME_FA="$PROJECT_ROOT/00_raw/ref/sacCer3/genomes/sacCer3.fa"

FEATURES=(
"${ANNO_DIR}/sacCer3_ARS_oridb_confirmed.midpoints.bed"
"${ANNO_DIR}/sacCer3.ensGene.mRNA_TES.midpoints.bed"
"${ANNO_DIR}/sacCer3.ensGene.mRNA_TSS.midpoints.bed"
"${ANNO_DIR}/sacCer3.ensGene.ncRNA.midpoints.bed"
"${ANNO_DIR}/sacCer3.ensGene.snoRNA.midpoints.bed"
"${ANNO_DIR}/sacCer3.ensGene.tRNA.midpoints.bed"
"${ANNO_DIR}/sacCer3.G4motifs.midpoints.bed"
)

# Set logging
SCRIPT="$0"
RUNLOG="$RUN_DIR"/run.log
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ----------------------------- Compile feature file -----------------------------

echo "[$(date)] Compiling feature file..."

truncate -s 0 annotations.bed

for bed in "${FEATURES[@]}"; do
  echo "$bed"

  base=$(basename "${bed}" .midpoints.bed)
  echo "${base}"

  awk -v OFS="\t" -v name="${base}" '{
  # fill missing fields with "."
  if (NF < 6) {
    for (i = NF + 1; i <= 6; i++) $i = "."
  }
  print $1, $2, $3, name, $5, $6
}' "${bed}" >> annotations.bed

# Sort the annotations file
sort -k1,1 -k2,2n annotations.bed > annotations.bed.sorted
mv annotations.bed.sorted annotations.bed

done


# Narrowpeak: 1chrom|2chromStart|3chromEnd|4name|5score|6strand|7signalValue|8pValue|9qValue|10peak
# BED6 format (chrom|chromStart|chromEnd|name|score|strand)


# ----------------------------- Build the feature matrix -----------------------------

echo "[$(date)] Building the feature matrix..."

find "$PEAK_DIR" -type f -name '*_peaks.narrowPeak' -print0 |
while IFS= read -r -d '' f; do
  # Proper logging with printf placeholder
  printf '[%s] Processing file %s...\n' "$(date '+%a %b %d %T %Z %Y')" "$f"

  base="$(basename "$f" '_peaks.narrowPeak')"

  nucBed -fi "$GENOME_FA" -bed "$f" \
  | cut -f1-10,12 \
  | tail -n +2 \
  | awk 'BEGIN {OFS="\t"} {summit = $2 + $10; print $1, summit, summit + 1, $4, $9, $2, $3, $11}' \
  | sort -k1,1 -k2,2n \
  > temp_"${base}"



  # Generate header
  header="chrom\tpeak_start\tpeak_end\tpeak_name\tqValue\tGC_pct\tfeature_name\tfeature_distance"

  # Use the peak summit from the NarrowPeak file to define the closest feature, report only the first (need to retain constant order and number of lines)
  # Modify the input temp1 (narrowpeak + GC%) file to include only columns that are needed:
  # Input a col order (col numbers after awk, 8 total): $1 chrom, $2 summit_start, $3 summit_end, $4 peak_name, $5 qValue, $6 peak_start, $7 peak_end, $8 GC_pct
  # Input b col order (col numbers after closestBed, 8+6+1=15 total): $9 chrom, $10 feature_start, $11 feature_end, $12 feature_name, $13 score, $14 strand, #15 closest_distance
  # Output col order: $1 chrom, $2 peak_start, $3 peak_end, $4 peak_name, $5 qValue, $6 GC_pct, $7 feature_name, $18 feature_distance
  closestBed -d -t all \
	-a temp_"$base" \
	-b annotations.bed | \
	awk -v header="$header" 'BEGIN {OFS="\t"; print header} {print $1, $2, $3, $4, $5, $8, $12, $15}' > "$base"_featureMatrix.tsv
done

rm *temp*

echo "[$(date)] Feature matrix files generated"

echo "The following counts are found in the 'feature_name' field:"
awk '{
    # Increment the count for each unique string in the fourth column
    count[$4]++
}
END {
    # Print counts for each unique string
    for (key in count) {
        print key ": " count[key]
    }
}' annotations.bed


