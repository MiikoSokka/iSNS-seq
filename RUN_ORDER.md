# iSNS-seq: how to rebuild the project from this repository

Every script finds the project root with `git rev-parse`, so run them from
inside a clone. Tool versions and conda environments: `07_workflows/envs/`.

## 1. Inputs (`00_raw/`)

Run these in `05_scripts/01_fetch_ref/`. Each script checks what it downloads
against a recorded MD5 checksum, and `--verify` re-checks files already on disk.

| Script | What it gets |
|---|---|
| `01_fetch_genomes.sh`, `02_fetch_annotations.sh` | sacCer3 genome and GTF (UCSC), listed in `01_config/*.manifest.tsv` |
| `03_fetch_RNAseq.sh` | yeast RNA-seq GSE162197 |
| `04_fetch_encode_totalRNA_mESC.sh` | ENCODE mESC total RNA bigwigs |
| `05_fetch_manual_downloads.sh` | hg38 / mm10 / mm9 public datasets (GEO, UCSC, blacklist) and the G4 table |
| `06_fetch_fastq_ENA.sh` | this study's reads, ENA PRJEB95115 (about 40 min over FTP) |
| `07_fetch_JohnUrban_files.sh` | OK-seq summits and FORK-seq files from github.com/JohnUrban/iSNS-seq |

These are stored in git because nothing serves them to scripts: the OriDB
table, Hawkins 2013 `mmc2.xlsx`, the ORC summits, and the spike-in FASTAs. Each
has a README.txt next to it.

Check the result with `md5sum -c 00_raw/MANIFEST.md5` (on macOS,
`brew install coreutils` and use `gmd5sum -c`). The manifest also covers files
that the preprocessing scripts in step 2 produce, so run the check after step 2.
`00_raw/MANIFEST_unused.md5` lists files that the original project held but
that no analysis reads; see `00_raw/ref/sacCer3/published/README.txt`.

## 2. Reference preprocessing (`05_scripts/02_preprocess_ref/`)

Run in this order: `01`–`04` (OriDB classes, GTF classes, G4, spike-in genome),
then `10` (sacCer1→sacCer3 liftover), then `05` (midpoints; it needs the lifted
BED files from `10`), `06` (RNA-seq), `11`–`15` (mouse tracks: Cayrou liftover,
Pratto peaks, tRNA genes, ENCODE averages), and `20`–`21` (FASTA index, bowtie2
index). Details: `05_scripts/02_preprocess_ref/README.txt`.

Tested 2026-12-23 in a fresh clone: all fetch scripts and all preprocessing
steps, then `md5sum -c 00_raw/MANIFEST.md5`, reproduced all 200 entries byte
for byte (the four fastq files from ENA included). About 11 GB of downloads and
1.5 hours. The first pass exposed three bugs (a GEO download that did not resume,
no script for `mm10.chrom.sizes` and `mm10.fa.fai`, and stale empty midpoint
files not being rebuilt); after the fixes the failed steps were rerun in the
same clone.

Three of those entries, `sacCer3_spikeins.fa{,.gz,.fai}`, hold the checksums of
the rebuilt files, not of the paper's copy. The paper's copy was built in
October 2025, before commit 97df1f2 (July 2026) uppercased 132 soft-masked
bases in `BKGmimic.fa` and added a final newline to `SNSmimic.fa`. The sequence
is the same, and the bowtie2 index (case-insensitive) is identical to the one
used for mapping, so the mapping is unaffected.

## 3. Mapping (`05_scripts/03_map_data/`, Oscar HPC)

`01_map.sbatch.sh` (bowtie2, reads `01_config/samples.tsv`) → `02_dedup.sh` →
`03_run_coverage.sh`. Output: `02_intermediate/bam_*`, `03_results/tracks/`.
Spike-in and chrM filtering: `99_cache/03_remove_spikeinChrM_from_BAMs.sh`.

## 4. Peaks and per-gene tables

- `05_scripts/04_peak_calling/01_callPeaks_macs3_q05.sh` and
  `02_callPeaks_macs3_q5.sh.sh` (the final analyses use both, mostly q0.05), then `20_shufflePeaks.sh` and `21_convertBdgtoBw.sh`.
  Output: `03_results/peaks/macs3_q0.05`, `macs3_q0.5`.
- `05_scripts/05_RNAseqCorrelation/01_generate_ZscoreFiles.sh`, `02_generate_splitFiles.sh`
  → `03_results/RNAseqCorrelations/`.

## 5. Analyses → figure folders

Only the `final*` folders under `06_analysis/` feed the figures. The
`exploratory*` folders are kept for the record.

| Script (under `06_analysis/`) | Output in `04_figures/` |
|---|---|
| `analysis_euler/notebooks/final/run_all.sh` | `eulerPlots/` |
| `analysis_heatmap_SNSoverORI/notebooks/final/generate_heatmaps_referencepoint.sh` | `heatmap_SNSoverORI/` |
| `analysis_efficiency_hawkins_smith/{hawkins_timecourse,smith_okazaki}/` (liftover → quartiles → heatmaps; see its readme.txt) | `heatmap_SNSoverORI_efficiencyQuartiles/` |
| `analysis_heatmap_SNSoverFeatures/notebooks/final/generate_heatmaps_{G4,tRNAsEtAl}.sh` | `heatmap_features/` |
| `analysis_heatmap_RNAseq/notebooks/final/generate_heatmaps.sh` | `heatmap_RNAseqOverSNSpeaks/` |
| `analysis_correlationSNSvsRNA/notebooks/final/run_correlations.sh` | `correlation_SNS_RNAseq/` |
| `analysis_correlationSNSvsRNA_byLength/notebooks/final/run_plotting.sh` | `correlation_SNS_RNAseq_byLength/` |
| `analysis_correlationSNSvsRNA_heatmaps/notebooks/final/run_heatmaps.sh` | `correlation_heatmap_SNS_RNAseq/` |
| `analysis_RecallPrecision/notebooks/final_graphs/run_{comparison,ORCsweep,FORK}.sh`, `final_graphs_efficiency/run_comparison.sh` | `sensitivity_and_recall/` |
| `analysis_RecallPrecision/notebooks/final_originsenseStats_py{2,3}/` | `sensitivity_and_recall/originsensestats*` |
| `analysis_RecallPrecision_tSNS/notebooks/final_originsenseStats*/` | `sensitivity_and_recall_highlyExpressingGenes/` |
| `analysis_UMAP/notebooks/final/` (`generateFeatureMatrix.sh`, then the two notebooks) | `UMAP/` |
| `analysis_spikeinCounts/notebooks/final/run_spike-in_summary.py`, `plot_spikeins.R` | `spikein_CPMs/` (`ratios.tsv` was made by hand in Excel and is in git) |
| `analysis_RIAN/generate_heatmaps_referencepoint_RIANoverORI.sbatch.sh` (Oscar) | `heatmap_RIANoverORI/` |
| `analysis_RIAN_mouse{,_spikein}/run_all.sbatch.sh` (Oscar) | `correlation_RIAN_mouse{,_spikein}/` |
| `analysis_RNaseH_specificity/01`–`12` in order (see its README.txt) | `RNaseH_specificity/` |

`04_figures/IGV_snapshots/` were exported by hand from IGV; the session file
(`.xml`) is in git.

## Environments

| Environment | Used by |
|---|---|
| conda `base` (deepTools 3.5.4) | all `computeMatrix` / `plotHeatmap` / `multiBigwigSummary` steps run on the Mac |
| conda `macs3` | peak calling |
| conda `py27` | `originsense.py` (Python 2) steps |
| conda `sns-seq` | `originsense_py3.py` steps |
| conda `umap_v2` | UMAP notebooks |
| Homebrew bedtools 2.31.1, samtools; UCSC Kent binaries; R 4.3.2 | everywhere, outside conda |
| Oscar modules and the Oscar `deeptools` env | `*.sbatch.sh` |
