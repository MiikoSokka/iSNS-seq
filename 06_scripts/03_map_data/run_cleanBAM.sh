#!/bin/zsh

# After running the run_markduplicates.sh, make clean bam files (.clean.bam, .celan.bam.bai)

caffeinate -im &

OUTDIR=./BAM
GENOMEINDEX=./ref_genome/bt2_sacCer3-spike
GSIZE=11793941
SAMPLE=(
"MSL3_01"
"MSL3_02"
"MSL3_03"
"MSL3_04"
"MSL3_05"
"MSL3_06"
"MSL3_07"
"MSL3_08"
"MSL3_09"
"MSL3_10")



####### Create cleaned BAM files

for i in "${SAMPLE[@]}"; do
  printf "\nClean BAM "${i}"...\t"
  date
  samtools view -b -F1028 -f3 -q2 -o "$OUTDIR"/"${i}".clean.bam "$OUTDIR"/"${i}"_dup.bam     #F excludes unmapped reads and duplicates, f includes only paired, properly mapped reads
  printf "\n"${i}" done.\t"
  date
done

## BAM indexing
printf "\nPrepare bam indexes...\n"
for i in ${SAMPLE[@]}; do
    samtools index "$OUTDIR"/"${i}".clean.bam
done

printf "\nAll tasks completed."

killall caffeinate