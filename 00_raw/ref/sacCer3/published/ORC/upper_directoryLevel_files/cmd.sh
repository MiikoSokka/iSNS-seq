#!/bin/bash
# exit when any command fails
set -e
#################################################################

BT2=/mnt/sequence/jurban/software/bowtie2/bowtie2-2.4.4-linux-x86_64/bowtie2
BUILD=/mnt/sequence/jurban/software/bowtie2/bowtie2-2.4.4-linux-x86_64/bowtie2-build

G=/mnt/sequence/jurban/base/miiko/yeast/genome/sacCer3-spike.genome
BT2IDX=/mnt/sequence/jurban/base/miiko/yeast/genome/sacCer3

CONTROLBAMDIR=/mnt/sequence/jurban/base/miiko/yeast/data/belsky/gdna/mergebam

BAMDIR=bam
BDGDIR=bedgraph
BWDIR=bigwig
PEAKDIR=peaks
P=8


function bamit {
  while read line ; do 
    PRE=$( echo $line | awk '{print $1}' )
    R1=$( echo $line | awk '{print $2}' )
    OUTBASE1=${BAMDIR}/${PRE}-optimizedlocal
    OUTBASE2=${BAMDIR}/${PRE}-enhancedlocal
    OUTBASE3=${BAMDIR}/${PRE}-enhancedendtoend
    ERR1=${OUTBASE1}.err.txt
    ERR2=${OUTBASE2}.err.txt
    ERR3=${OUTBASE3}.err.txt
    BAM1=${OUTBASE1}.bam
    BAM2=${OUTBASE2}.bam
    BAM3=${OUTBASE3}.bam
    ## since reads are 30 bp - the diff between opt and enhanced is prob not worth exploring.
    ${BT2} -p ${P} --local -q -D 500 -R 3 -N 0 -L 19 -i C,1,0 --soft-clipped-unmapped-tlen  -x ${BT2IDX} -U ${R1} 2> ${ERR2} | samtools sort -@ ${P} -T ${OUTBASE2} 2>> ${ERR2} > ${BAM2} & 
    ${BT2} -p ${P} --end-to-end -q -D 500 -R 3 -N 0 -L 19 -i C,1,0 -x ${BT2IDX} -U ${R1} 2> ${ERR3} | samtools sort -@ ${P} -T ${OUTBASE3} 2>> ${ERR3} > ${BAM3} & 

  done < fastq.fofn
  wait
}


function bedit {
  for BAM in ${BAMDIR}/*.bam ; do 
    PRE=$( basename $BAM .bam )
    bedtools genomecov -bga -g $G -ibam ${BAM} | sortBed -i - > ${BDGDIR}/${PRE}.bedGraph &
    bedtools genomecov -d -5 -strand + -g $G -ibam ${BAM}  > ${BDGDIR}/${PRE}-5pdepth-plus.txt &
    bedtools genomecov -d -5 -strand - -g $G -ibam ${BAM} > ${BDGDIR}/${PRE}-5pdepth-minus.txt &
  done 
  wait
}

function kentit {
  for BAM in ${BAMDIR}/*.bam ; do 
    PRE=$( basename $BAM .bam )
    BDG=${BDGDIR}/${PRE}.bedGraph
    BW=${BWDIR}/${PRE}.bw
    bedGraphToBigWig ${BDG} ${G} ${BW}
  done 
  wait
}

function macsit {
  NOMODEL="--nomodel --extsize 100"
  if [ $# -gt 0 ]; then if [ $1 == "explore" ] ; then FRAGPARAMS="--mfold 2 200" ; else FRAGPARAMS=${NOMODEL} ; fi ; else  FRAGPARAMS=${NOMODEL} ; fi  ## default mfold 5 50 ; had to try 2 50, 2 100 and 2 200 to finally get enough peaks to work with. rep2 ests were 50-85; rep1 120-135. I will just use 100 for all.
  RSEED=${RANDOM}
  #	trying to model frag size	...	EXT=30 # readsize = 30
  DIR1=${PEAKDIR}/01-nocontrol-kall-q01-callsummits/
  DIR2=${PEAKDIR}/02-nocontrol-kall-q01/
  DIR3=${PEAKDIR}/03-nocontrol-kauto-q001/
  DIR4=${PEAKDIR}/04-nocontrol-k1-q001/

  DIR5=${PEAKDIR}/01-control-kall-q01-callsummits/
  DIR6=${PEAKDIR}/02-control-kall-q01/
  DIR7=${PEAKDIR}/03-control-kauto-q001/
  DIR8=${PEAKDIR}/04-control-k1-q001/

  for D in DIR1 DIR2 DIR3 DIR4 DIR5 DIR6 DIR7 DIR8; do
    mkdir -p ${!D}/tmp
  done

  for BAM in ${BAMDIR}/*.bam ; do 
    PRE=$( basename $BAM .bam )
    BASE=${PRE}_seed${RSEED}
    macs3 callpeak --tempdir ${DIR1}/tmp ${FRAGPARAMS} -t ${BAM} -g ${GSIZE} --keep-dup all --outdir ${DIR1} -n ${BASE} --bdg --SPMR -q 0.01 --seed ${RSEED} --call-summits 2> ${DIR1}/${BASE}.macs3.err &
    macs3 callpeak --tempdir ${DIR2}/tmp ${FRAGPARAMS} -t ${BAM} -g ${GSIZE} --keep-dup all --outdir ${DIR2} -n ${BASE} --bdg --SPMR -q 0.01 --seed ${RSEED} 2> ${DIR2}/${BASE}.macs3.err &
    macs3 callpeak --tempdir ${DIR3}/tmp ${FRAGPARAMS} -t ${BAM} -g ${GSIZE} --keep-dup auto --outdir ${DIR3} -n ${BASE} --bdg --SPMR -q 0.001 --seed ${RSEED} 2> ${DIR3}/${BASE}.macs3.err &
    macs3 callpeak --tempdir ${DIR4}/tmp ${FRAGPARAMS} -t ${BAM} -g ${GSIZE} --keep-dup 1 --outdir ${DIR4} -n ${BASE} --bdg --SPMR -q 0.001 --seed ${RSEED} 2> ${DIR4}/${BASE}.macs3.err &


    PARAM=$( echo ${PRE} | awk '{gsub(/-|\./,"\t"); print $NF}' ) #belsky-2015-brdu-rep1-enhancedendtoend.bam
    CONTROL=$( echo ${CONTROLBAMDIR}/*${PARAM}*50bp*bam )

    echo ${CONTROL} >> info.txt	#debug and erase
    ls ${CONTROL} >> info.txt	#debug and erase
    macs3 callpeak ${FRAGPARAMS} --tempdir ${DIR5}/tmp -t ${BAM} -c ${CONTROL} -g ${GSIZE} --keep-dup all --outdir ${DIR5} -n ${BASE} --bdg --SPMR -q 0.01 --seed ${RSEED} --call-summits 2> ${DIR5}/${BASE}.macs3.err &
    macs3 callpeak ${FRAGPARAMS} --tempdir ${DIR6}/tmp -t ${BAM} -c ${CONTROL} -g ${GSIZE} --keep-dup all --outdir ${DIR6} -n ${BASE} --bdg --SPMR -q 0.01 --seed ${RSEED} 2> ${DIR6}/${BASE}.macs3.err &
    macs3 callpeak ${FRAGPARAMS} --tempdir ${DIR7}/tmp -t ${BAM} -c ${CONTROL} -g ${GSIZE} --keep-dup auto --outdir ${DIR7} -n ${BASE} --bdg --SPMR -q 0.001 --seed ${RSEED} 2> ${DIR7}/${BASE}.macs3.err &
    macs3 callpeak ${FRAGPARAMS} --tempdir ${DIR8}/tmp -t ${BAM} -c ${CONTROL} -g ${GSIZE} --keep-dup 1 --outdir ${DIR8} -n ${BASE} --bdg --SPMR -q 0.001 --seed ${RSEED} 2> ${DIR8}/${BASE}.macs3.err &

  done
  wait
  for F in ${PEAKDIR}/*/*.bdg ; do
    BDG=$( echo ${F} | awk '{sub(".bdg",".bedGraph"); print}' )
    BW=$( echo ${F} | awk '{sub(".bdg",".bw"); print}' )
    mv ${F} ${BDG}
    bedGraphToBigWig ${BDG} ${G} ${BW} &
  done
  wait
}





mkdir -p ${BAMDIR}
mkdir -p ${BDGDIR}
mkdir -p ${BWDIR}
mkdir -p ${PEAKDIR}

echo Mapping > info.txt
#bamit
echo coverage >> info.txt
echo bedtools >> info.txt
#bedit
echo kenttools >> info.txt
#kentit
echo macs >> info.txt
GSIZE=$( awk '{s+=$2}END{print s}' ${G} )
echo -e "GSIZE\t${GSIZE}" >> info.txt
#macsit explore
macsit
echo DONE!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! >> info.txt

