To fetch reference files, run 01_fetch_genomes.sh and 02_fetch_annotations.sh.
They depend on genomes.manifest.tsv and annotations.manifest.tsv, respectively, that recide in 01_config folder.

The known origins need to be downloaded manually from OriDB. Copy the tab-delimited data from https://cerevisiae.oridb.org/data_output.php?main=sc_ori&table=sc_ori&ext_format=BED;FASTA;&format=tab and store in 00_raw/ref/sacCer1/annotations/oridb as sacCer1_ARS_oridb.tsv.

The G4 motifs (DatasetS1.TXT) need to be downloaded manually from the publication site. They can be found directly in https://storage.googleapis.com/plos-corpus-prod/10.1371/journal.pcbi.1000861/1/pcbi.1000861.s001.txt?X-Goog-Algorithm=GOOG4-RSA-SHA256&X-Goog-Credential=wombat-sa%40plos-prod.iam.gserviceaccount.com%2F20251003%2Fauto%2Fstorage%2Fgoog4_request&X-Goog-Date=20251003T112416Z&X-Goog-Expires=86400&X-Goog-SignedHeaders=host&X-Goog-Signature=9aa7ed36351846691075714c3fe47d739e29ef6152de673d48bf9a4c35809bf16c52087638e186928217538eb3975b496d1b1f18bf4af9a5f2ca3c0452aa618c151fe1d0a3190be77e8d242601ebf92e8f1961986ec5728bb60b16d1c1395c58d42a53bcee4484af7ba071d900d3a3e621331c3d8b40ff73bd127dd415b1614fb73dfa9bfab169c22b12509caa20734d3a1352c777ce99fa0608756c4540784dee8ee24051dc8f9fe3034ca68e650e971d428bfb9960c13d89dd8fd354c2c5534aec22b1772232dddfeda89973e995d19ede97412dd90ee626b14e25165a8a33f252bd7eb7eb6c5c4b4cddb29a61027eea7d5ae1c378f4f34a76ebb7f2401025 or alternatively dataset S1 from https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1000861.

04_fetch_encode_totalRNA_mESC.sh
Downloads ENCODE total RNA-seq (rRNA-depleted, not poly-A selected) bigwigs for
mouse ES-E14 cells (ENCSR000CWC; same 129/Ola E14 lineage as the E14TG2a cells
used for RIAN-seq elsewhere in this project). mm10, strand-specific, 2 biological
replicates, unique-reads and all-reads signal per strand (8 files).
Output: 00_raw/ref/mm10/published/encode_totalRNA_mESC/.
See ../02_preprocess_ref/15_average_encode_totalRNA_mESC.sh for the replicate-averaged
IGV-viewing tracks.

05_fetch_manual_downloads.sh
Re-downloads the public reference files that were originally fetched by hand
from GEO, UCSC, the Boyle lab blacklist repository and PLOS, and checks each one
against the MD5 of the copy used for the paper (recorded 2026-12-22):
  hg38: GSE254471 HEK293T RIAN bigwigs, GSE128477 core/stochastic origins,
        hg38.chrom.sizes (chr1-22, X, Y only), hg38-blacklist.v2.bed
  mm10: mm10.fa, li_RIAN mESC bigwigs (GSM8042848-52), Pratto GSE148327 bigwigs
        and OriSSDS_Peaks bedgraphs
  mm9:  Cayrou GSE68347 wigs (input to 02_preprocess_ref/11_liftover_mm9_to_mm10_cayrou.sh)
  sacCer1: G4 DatasetS1.TXT
Options: --check (only test that every URL still answers), --verify (only check
the MD5s of files already on disk).

06_fetch_fastq_ENA.sh
Downloads this study's reads from ENA project PRJEB95115 (runs ERR15973898-900,
ERR15973921) into 00_raw/fastq/<sample_id>/ under the Novogene file names, and
checks them against the Novogene MD5s. Uses ENA FTP with resume; about 40 min.

07_fetch_JohnUrban_files.sh
Downloads the OK-seq OEM summits and the FORK-seq files the analyses use from
https://github.com/JohnUrban/iSNS-seq, pinned to commit ad4b5dd, and checks MD5s.

Kept in git instead of fetched, each with a README.txt beside it:
  00_raw/ref/sacCer1/annotations/oridb/sacCer1_ARS_oridb.tsv (OriDB is a live database)
  00_raw/ref/sacCer1/published/2013_hawkins/mmc2.xlsx (no scriptable download)
  00_raw/ref/sacCer3/published/ORC/04-control-k1-q001/*_summits.bed.gz (not public elsewhere)
  00_raw/ref/sacCer3/genomes/spikeins/{BKG,SNS}mimic.fa
  01_config/ (manifests read by 01_ and 02_fetch scripts; samples.tsv)

All of 00_raw that the analyses need is listed with MD5s in 00_raw/MANIFEST.md5.
