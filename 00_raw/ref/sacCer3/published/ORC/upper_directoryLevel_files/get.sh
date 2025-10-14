module load sratoolkit/2.8.0 



fastq-dump --accession SRR1261246 --split-files --gzip &
fastq-dump --accession SRR1261247 --split-files --gzip &


wait
