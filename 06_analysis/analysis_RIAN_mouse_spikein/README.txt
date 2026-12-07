Same analysis as ../analysis_RIAN_mouse, except the li_RIAN group uses the three
spike-in tracks (GSM8042850_..._Spike-in_Ctrl_rep1, GSM8042851_..._Spike-in_Ctrl_rep2,
GSM8042852_..._Spike-in_RNASEH) instead of the WT rep1/rep2 tracks. cayrou_liftover
and pratto inputs are identical to ../analysis_RIAN_mouse.

RNaseH is an RNase H-treated sample, not a biological replicate of the Ctrl condition,
so it is NOT averaged together with Ctrl_rep1/rep2 - it is kept as its own independent
track everywhere (both in 02's individual matrix and in 03's "averaged" matrix, where
it sits alongside the Ctrl mean rather than being folded into it).

Pratto uses the 5 ALL.frags.RPKM replicate bigwigs (WT_Rep1..WT_Rep5, continuous
fragment coverage) - NOT the OriSSDS_Peaks bedgraphs also present in
00_raw/ref/mm10/published/pratto/, which are called peak sets rather than signal
and aren't meaningful to genome-wide-correlate against continuous coverage tracks.

01_average_replicates.sh
Generates replicate-averaged bigwigs (mean, equal-weighted) for li_RIAN spike-in Ctrl
(Ctrl_rep1+Ctrl_rep2 only - RNaseH excluded), cayrou_liftover (rep1+rep2+rep3), and
pratto (ALL.frags.RPKM rep1-5), via ../../05_scripts/tools/average_bigwigs.sh. Output:
02_intermediate/bigwig_averages_RIAN_mouse_spikein/{li_RIAN_spikein_Ctrl_mean,cayrou_mean,pratto_mean}.mm10.bw.

02_correlation_individual.sh
All-individual-tracks correlation matrix: every one of the 11 individual bigwigs
(li_RIAN spike-in Ctrl_rep1/Ctrl_rep2/RNaseH, cayrou_liftover rep1/2/3, pratto
ALL.frags.RPKM rep1-5) correlated pairwise.
Output: 04_figures/correlation_RIAN_mouse_spikein/individual/ (heatmap + scatterplot + matrix.tab).

03_correlation_averaged.sh
Replicate-collapsed correlation matrix: one track per dataset/condition -
li_RIAN spike-in Ctrl mean, li_RIAN spike-in RNaseH (independent, not averaged),
cayrou_liftover mean, pratto mean - correlated pairwise. Requires
01_average_replicates.sh to have been run first.
Output: 04_figures/correlation_RIAN_mouse_spikein/averaged/ (heatmap + scatterplot + matrix.tab).

04_generate_signal_tracks.sh
Replicate-averaged SIGNAL bigwigs for genome-browser viewing
(li_RIAN_spikein_Ctrl_mean.signal.bw, cayrou_mean.signal.bw, pratto_mean.signal.bw),
via deeptools bigwigAverage at 50bp bins. Distinct from 01's 10kb-binned *_mean.mm10.bw,
which exist only to feed the correlation analysis and are too coarse to inspect real
signal shape/magnitude. RNaseH is not averaged - its raw bigwig is already single-sample.
Output: 02_intermediate/bigwig_averages_RIAN_mouse_spikein/*.signal.bw.

run_all.sbatch.sh
Oscar SLURM wrapper that runs 01, 02, 03 in sequence inside a deeptools conda env.
