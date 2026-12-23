ORC ChIP-seq peak summits used as a reference origin set (analysis_RecallPrecision).

Only the four *_seed10468_summits.bed.gz files in this folder are in git. The
other MACS3 outputs (narrowPeak, xls, pileup and lambda tracks) and the BAMs in
../bam and ../bigwig are not: they can be rebuilt as described below.

Made by: John Urban, 2021-09 (sent to Miiko Sokka with the other files under
00_raw/ref/sacCer3/published/).

Input reads: Belsky et al. 2015 ORC ChIP-seq, asynchronous yeast, single-end 50 bp.
  rep1 = SRR1261246, rep2 = SRR1261247
  (fetch: ../upper_directoryLevel_files/get.sh)

Mapping: bowtie2 2.4.4 to sacCer3 plus spike-ins, two modes per replicate
(../upper_directoryLevel_files/cmd.sh, function bamit):
  enhancedlocal:    --local -q -D 500 -R 3 -N 0 -L 19 -i C,1,0 --soft-clipped-unmapped-tlen
  enhancedendtoend: --end-to-end -q -D 500 -R 3 -N 0 -L 19 -i C,1,0
then samtools sort.

Peak calling: MACS 3.0.0a6 (cmd.sh, function macsit, the DIR8 call). Command line
as recorded in each *_peaks.xls, for rep1 enhancedlocal:
  macs3 callpeak --nomodel --extsize 100 \
    -t bam/belsky-2015-orc-async-rep1-enhancedlocal.bam \
    -c belsky2015-gdna-enhancedlocal-50bp-mergedreps.bam \
    -g 12159476 --keep-dup 1 --bdg --SPMR -q 0.001 --seed 10468 \
    -n belsky-2015-orc-async-rep1-enhancedlocal_seed10468
The control (-c) is Belsky 2015 genomic DNA, both replicates merged, mapped in
the same mode as the ChIP BAM. That control BAM was never transferred here, and
its SRA accessions are not recorded in this project.
The seed 10468 came from $RANDOM in cmd.sh, so it is written down here; use
--seed 10468 when rebuilding. -g 12159476 is the summed length of sacCer3 plus
spike-ins.

Files:
  belsky-2015-orc-async-rep{1,2}-enhanced{local,endtoend}_seed10468_summits.bed.gz
