This folder contains scripts to map the fastq files to sacCer3 genome.

01_map.sbatch.sh
01_map.sh
Mapping was done on Oscar HPC Slurm cluster using 24 cores.
Fastq files and bt2 indexes were transferred to Oscar with:
$ rsync -azvp --progress fastq/  msokka@ssh.ccv.brown.edu:/users/msokka/nneretti/msokka/iSNS-seq/00_raw/fastq
$ rsync -azvp --progress indexes/ msokka@ssh.ccv.brown.edu:/users/msokka/nneretti/msokka/iSNS-seq/00_raw/ref/sacCer3/genomes/indexes
After the mapping was done, the bam files were downloaded running (under the 02_intermediate/)
$ rsync -azvp --progress msokka@ssh.ccv.brown.edu:/users/msokka/nneretti/msokka/iSNS-seq/02_intermediate/bam_raw .

02_intermediate/bam_raw ./bam_raw
The ./logs were manually transferred.

03_remove_spikeinChrM_from_BAMs.sh
Uses samtools to filter spikeins, chrM from the dedup_BAM files.

04_run_coverage.sh
The coverage (CPM) is run on raw, dedup and dedup_nospikeinChrM bam files.