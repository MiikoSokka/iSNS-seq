# iSNS-seq

Analysis code for:

> Sokka M, Urban JM, Neretti N, Gerbi SA (2026). **Improved short nascent
> strand sequencing (iSNS-seq) enhances DNA replication origin detection and
> reduces non-origin biases.** *eLife*.
> [doi:10.7554/eLife.113114](https://doi.org/10.7554/eLife.113114)

## Abstract

Identifying DNA replication origins in human and other metazoan genomes has
been challenging, as highlighted by the fact that various methods for mapping
them have produced conflicting results. A popular method, short nascent strand
sequencing (SNS-seq), enriches newly replicated short single-stranded DNA by
size selection and λ-exonuclease (λ-exo) digestion of parental DNA.
Surprisingly, SNS-seq has never been validated in *Saccharomyces cerevisiae*
where origins have been well characterized genome-wide. We improved the SNS-seq
protocol through biochemical optimization and benchmarked its origin-mapping
sensitivity and precision with traditional SNS-seq in asynchronous populations
of *S. cerevisiae*. The improved SNS-seq protocol significantly enhanced the
enrichment of origin-derived DNA. Strikingly, the traditional SNS-seq failed to
detect known origins and instead enriched non-origin DNA, likely arising from
RNA:DNA hybrids. These findings have important implications for the
interpretation of previously published datasets that rely on λ-exo for origin
mapping. Overall, our biochemical and genomic analyses help unravel the mystery
of the inconsistencies between SNS-seq and other techniques used to map DNA
replication origins genome-wide.

## What is in this repository

The scripts behind the figures: read mapping, peak calling, origin recall and
precision, heatmaps, RNA-seq correlations, spike-in counts, and the comparisons
with published mouse origin maps (SNS-seq, OriSSDS) and RIAN-seq data. In the
code, tSNS is traditional SNS-seq and iSNS is the improved protocol.

The OK-seq, FORK-seq and ORC ChIP-seq reference sets used for benchmarking were
processed by John Urban. His code is at
[github.com/JohnUrban/iSNS-seq](https://github.com/JohnUrban/iSNS-seq).

## Data

Sequencing reads from this study are at ENA, project
[PRJEB95115](https://www.ebi.ac.uk/ena/browser/view/PRJEB95115):

| Sample | ENA run | Library |
|---|---|---|
| MSL3_02 | ERR15973900 | tSNS, replicate 1 |
| MSL3_08 | ERR15973921 | tSNS, replicate 2 |
| MSL3_03 | ERR15973898 | iSNS, replicate 1 |
| MSL3_09 | ERR15973899 | iSNS, replicate 2 |

All four are paired-end. `01_config/samples.tsv` maps sample IDs to fastq files.

Reference sets from
[github.com/JohnUrban/iSNS-seq](https://github.com/JohnUrban/iSNS-seq) are
fetched by `05_scripts/01_fetch_ref/07_fetch_JohnUrban_files.sh`, pinned to one
commit. The other public inputs (sacCer3 genome and annotation, OriDB, Hawkins et al. 2013 origin
efficiencies, yeast RNA-seq GSE162197, G-quadruplex motifs, and the mouse and
human datasets from GEO, ENCODE and UCSC) are listed with their source URLs
and MD5 checksums in `01_config/*.manifest.tsv` and the fetch scripts in
`05_scripts/01_fetch_ref/`.

## Rebuilding

Clone the repository, run the fetch scripts, then the preprocessing, mapping
and analysis scripts in the order given in [RUN_ORDER.md](RUN_ORDER.md). That
file also lists which script writes which figure folder. Conda environments
and tool versions are in `07_workflows/envs/`. Mapping and a few analyses ran
on a SLURM cluster (`*.sbatch.sh`); the rest ran on macOS.

`md5sum -c 00_raw/MANIFEST.md5` checks the rebuilt inputs against the files
used for the paper. Later steps are not expected to match byte for byte (the
shuffled control peak sets, for example, are drawn at random), but the results
should support the same conclusions.

## Layout

| Folder | Contents |
|---|---|
| `00_raw/` | inputs; only small files without a public download are in git |
| `01_config/` | sample sheet and download manifests |
| `05_scripts/` | fetching, reference preprocessing, mapping, peak calling |
| `06_analysis/` | one folder per analysis; `final*` subfolders feed the figures |
| `07_workflows/envs/` | conda environment exports |

`02_intermediate/`, `03_results/` and `04_figures/` are written by the scripts.
Git tracks only their run logs, the IGV session file and the hand-made
`spikein_CPMs/ratios.tsv`.

## License

GPL-3.0, see [LICENSE](LICENSE).
