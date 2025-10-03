#!/bin/zsh

# To mark duplicates, run this script first for the bam files obtained using bowtie2 (done in Oscar).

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


for i in "${SAMPLE[@]}"; do
  printf "\nMark duplicates for "${i}"...\t"
  date
  picard MarkDuplicates \
     --INPUT "$OUTDIR"/"${i}".bam \
     --METRICS_FILE "$OUTDIR"/"${i}"_metrics.txt \
     --OUTPUT "$OUTDIR"/"${i}"_dup.bam \
     --USE_JDK_DEFLATER #\     # Had to use these last parameters, otherwise the Java would end up in fatal error
#     --USE_JDK_INFLATER
  printf "\n"${i}" done.\t"
  date
done

printf "\nAll tasks completed."

killall caffeinate