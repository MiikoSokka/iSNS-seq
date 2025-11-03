#!/usr/bin/env bash
set -euo pipefail

# ------------------- Define git root -------------------
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi


# ------------------- Define directories and filepaths-------------------
RNASEQ_DIR="${PROJECT_ROOT}/00_raw/ref/sacCer3/published/RNAseq"
ANNO_DIR="${PROJECT_ROOT}/00_raw/ref/sacCer3/annotations"
GENOME_DIR="${PROJECT_ROOT}/00_raw/ref/sacCer3/genomes"

GENOME="${GENOME_DIR}/sacCer3.chrom.sizes"
GENESBED="${ANNO_DIR}/sacCer3.ensGene.mRNA.bed"

MATCHER="${PROJECT_ROOT}/05_scripts/tools/match_geneIDs.py"

# ------------------- Match the RNAseq signal to genes -------------------
find "${RNASEQ_DIR}" -type f -name "*.txt" -print0 |
while IFS= read -r -d '' file; do
  
  base=$(basename "$file" .txt)
  echo "Processing file $base.txt..."

  "$MATCHER" \
    --expr "$file" \
    --bed "$GENESBED" \
    --expr-col 2 \
    --bed-strip-suffix _mRNA \
    --out-bedgraph "${RNASEQ_DIR}"/"${base}.bedgraph"

done

# ------------------- Compute an average bedgraph of all six replicates -------------------
echo "Merging and averaging files..."
find "${RNASEQ_DIR}" -type f \( \
  -name "*_EV1_WT-1.bedgraph" -o \
  -name "*_EV1_WT-2.bedgraph" -o \
  -name "*_EV1_WT-3.bedgraph" -o \
  -name "*_EV1_WT-4.bedgraph" -o \
  -name "*_EV1_WT-5.bedgraph" -o \
  -name "*_EV1_WT-6.bedgraph" \
\) -print0 |
while IFS= read -r -d '' f; do
  base=$(basename "$f" .bedgraph)
  bedtools sort -i "$f" \
  | bedtools merge -i - -c 4 -o mean \
  > "${RNASEQ_DIR}"/"${base}.merged.bedgraph"
done

bedtools unionbedg -i "${RNASEQ_DIR}"/*_EV1_WT-{1..6}.merged.bedgraph \
| awk 'BEGIN{OFS="\t"}{
    s=0; n=0; for (i=4;i<=NF;i++) if ($i!=".") { s+=$i; n++ }
    if (n) print $1,$2,$3,s/n
}' \
| bedtools sort -i - \
> "${RNASEQ_DIR}/GSE162197_EV1_WT_average.bedgraph"

# ------------------- Convert bedgraphs to bigwigs -------------------
bedGraphToBigWig "${RNASEQ_DIR}/GSE162197_EV1_WT_average.bedgraph" "$GENOME" "${RNASEQ_DIR}/GSE162197_EV1_WT_average.bw"

echo "All done."