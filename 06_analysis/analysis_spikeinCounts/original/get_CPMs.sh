#!/bin/sh

BWDIR=../../BW_CPM_withDuplicates
SPIKE=(
arNS
arG4
)
SAMPLE=(
tSNS_rep1
iSNS_rep1
tSNS_rep2
iSNS_rep2
)

for i in "${SAMPLE[@]}"; do
   printf "Convert "${i}" to bedGraph"
   bigWigToBedGraph "$BWDIR"/"${i}".coverageWithDuplicates.bw "${i}".coverageWithDuplicates.bedGraph
done

truncate -s 0 spike_CPM.tsv

for i in "${SAMPLE[@]}"; do
   for j in "${SPIKE[@]}"; do
      awk -v sample="${i}" -v spike="${j}" -v OFS="\t" '{ if ($1 == spike) SUM +=$4} END {print sample, spike, SUM}' "${i}".coverageWithDuplicates.bedGraph >> spike_CPM.tsv
   done
done