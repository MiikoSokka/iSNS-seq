# iSNS-seq

Analysis code for:

> Sokka M, Urban JM, Neretti N, Gerbi SA (2026). **Improved short nascent
> strand sequencing enhances DNA replication origin detection and
> reduces non-origin biases.** *eLife*.
> [doi:10.7554/eLife.113114](https://doi.org/10.7554/eLife.113114)

## Abstract

Identifying DNA replication origins in human and other metazoan genomes has been challenging, as highlighted by the fact that various methods for mapping them have produced conflicting results. A popular method, short nascent strand sequencing (SNS-seq), enriches newly replicated short single-stranded DNA by size selection and λ-exonuclease (λ-exo) digestion of parental DNA. Surprisingly, SNS-seq has never been validated in Saccharomyces cerevisiae where origins have been well characterized genome-wide. Here we improved the SNS-seq protocol through biochemical optimization and benchmarked its origin-mapping sensitivity and precision against traditional SNS-seq in asynchronous populations of S. cerevisiae, a genetically tractable system that allows direct comparison against a well-defined set of confirmed origins. Relative to traditional SNS-seq, the improved protocol substantially increased enrichment of origin-derived DNA. Strikingly, traditional SNS-seq failed to detect known origins and instead enriched non-origin DNA, likely arising from RNA:DNA hybrids. These findings have important implications for the interpretation of previously published datasets that rely on λ-exo for origin mapping, and provide a proof-of-concept benchmark for extending this improved protocol to metazoan systems. Furthermore, our biochemical and genomic analyses help unravel the mystery of the inconsistencies between SNS-seq and other techniques used to map DNA replication origins genome-wide.


## What is in this repository

The scripts behind the published (and unpublished exploratory) figures. Read mapping, peak calling, origin recall and
precision, heatmaps, RNA-seq correlations, spike-in counts, and the comparisons
with published mouse origin maps (SNS-seq, OriSSDS) and RIAN-seq data. In the
code, tSNS is traditional SNS-seq and iSNS is the improved protocol.

For the OK-seq, FORK-seq and ORC ChIP-seq reference sets used for benchmarking, see [github.com/JohnUrban/iSNS-seq](https://github.com/JohnUrban/iSNS-seq).


## Data

Sequencing reads from this study are at ENA, project
[PRJEB95115](https://www.ebi.ac.uk/ena/browser/view/PRJEB95115):

| ENA run | Library |
|---|---|
| ERR15973900 | tSNS, replicate 1 |
| ERR15973921 | tSNS, replicate 2 |
| ERR15973898 | iSNS, replicate 1 |
| ERR15973899 | iSNS, replicate 2 |

## Layout

| Folder | Contents |
|---|---|
| `00_raw/` | inputs; only small files without a public download are in git |
| `01_config/` | sample sheet and download manifests |
| `05_scripts/` | fetching, reference preprocessing, mapping, peak calling |
| `06_analysis/` | one folder per analysis; `final*` subfolders feed the figures |
| `07_workflows/envs/` | conda environment exports |


## License

GPL-3.0, see [LICENSE](LICENSE).
