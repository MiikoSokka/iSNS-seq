#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT=$(git rev-parse --show-toplevel)

ORIS="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations/sacCer3_ARS_oridb_confirmed.midpoints.bed"
GENOME="$PROJECT_ROOT/00_raw/ref/sacCer3/genomes/sacCer3.chrom.sizes"

# Generate 100% matching set of origins
awk -v OFS="\t" '{print $1, $2, $3, "confirmed", NR}' "$ORIS" | sort -k1,1 -k2,2n > ORI_100pct.bed
PCT100='ORI_100pct.bed'

# Generate 0% matching set of origins
bedtools shift -i "$PCT100" -g "$GENOME" -s 1000 | sort -k1,1 -k2,2n > ORI_0pct.bed
PCT0='ORI_0pct.bed'

# Generate random 50% matching set of origins
{ shuf -n 205 "$PCT100"; shuf -n 205 "$PCT0"; } | sort -k1,1 -k2,2n > ORI_50pct.bed
