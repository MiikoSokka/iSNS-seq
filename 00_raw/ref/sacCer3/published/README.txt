Published yeast origin datasets, processed by John Urban (co-first author).
His code and notes: https://github.com/JohnUrban/iSNS-seq (cited below as
"John's repo"; the fetch script pins commit ad4b5dd).

Where each folder comes from in a fresh clone
---------------------------------------------
Used by the analyses:
  OK_02_OEM_summits/   OK-seq OEM summits, one per positive-OEM zone, ranked.
                       Fetched from John's repo (code/analyses/okseq/peakcalls)
                       by 05_scripts/01_fetch_ref/07_fetch_JohnUrban_files.sh.
  clusteredFORK/       FORK-seq initiation events (drive-download-.../FORKseq.inits.*),
                       5 kb clustered initiation zones, weighted centres and the
                       random sort orders. Fetched from John's repo
                       (code/analyses/fork) by the same script. The cmd*.sh files
                       here are in git.
  ORC/04-control-k1-q001/*_summits.bed.gz
                       ORC ChIP-seq summits. Kept in git; see the README.txt in
                       that folder for the exact MACS3 call and seed.
  RNAseq/              GSE162197, fetched by 05_scripts/01_fetch_ref/03_fetch_RNAseq.sh
                       and processed by 05_scripts/02_preprocess_ref/06_process_RNAseq.sh.

Not used by any analysis, not fetched by any script and not kept anywhere in
this project. John Urban may still have them; most can be regenerated from the
public reads with the code in John's repo:
  OK_01-OEM-signal/    genome-wide OEM bedGraphs/bigwigs behind OK_02 (IGV viewing)
  clusteredFORK/drive-download-.../FORKseq.inits.midpoints.roman.density.bedGraph
  ORC/bam, ORC/bigwig, the other seven ORC/0*-* peak folders, and the non-summit
  MACS3 outputs in ORC/04-control-k1-q001
  ORC/upper_directoryLevel_files/  John's ORC run log; cmd.sh, get.sh and
                       explore.sh are in git, as are the small text notes.

Rebuilding from the original reads (fallback)
---------------------------------------------
OK-seq (Smith & Whitehouse 2012): SRR364781, SRR364782 (paired-end).
  Steps: John's repo code/analyses/okseq/README.md and codebase/new-cmd.sh.
  bowtie2 --very-sensitive-local --soft-clipped-unmapped-tlen; keep concordant
  pairs with MAPQ >= 2 (samtools view -F 4 -f 3 -q 2); strand-specific fragment
  coverage (bedtools genomecov -bga -strand +/- -pc); strandSwitchMetrics.py
  -f 2 -F 2 -w 10000 --pseudocount 1 gives the OEM; summits of each contiguous
  positive-OEM zone, ranked by OEM, give OK_02_OEM_summits.
ORC ChIP-seq (Belsky et al. 2015): SRR1261246, SRR1261247 (single-end 50 bp).
  Steps: ORC/upper_directoryLevel_files/cmd.sh and
  ORC/04-control-k1-q001/README.txt. The genomic DNA control BAM it needs is
  not in this project.
FORK-seq: the per-molecule initiation calls came from the FORK-seq authors
  (Hennion et al.); their URL in 01_config/published.manifest.tsv returned
  404 on 2026-12-22; John's repo holds the copy used here. The
  clustering steps are in clusteredFORK/cmd*.sh and John's repo
  code/analyses/fork.
