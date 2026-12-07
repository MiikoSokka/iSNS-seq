Tests whether SNS-seq signal (Pratto, Cayrou) specifically tracks the
RNase-H-sensitive fraction of RIAN-seq signal (bona fide RNA:DNA hybrids),
rather than just correlating with total RIAN-seq signal (which could reflect
shared GC-content bias rather than R-loop specificity).

Inputs: li_RIAN spike-in Ctrl rep1/rep2 (untreated) + RNaseH (single
replicate - only one is available) vs pratto ALL rep1-5 + POS/NEG rep1 vs
cayrou_liftover rep1/2/3. No mm10 ENCODE blacklist exists in this repo, so
STEP 1 runs without blacklist filtering (noted in its log). No spike-in
scale-factor metadata file exists either - the li_RIAN bigwigs are already
named "Spike-in_Ctrl"/"Spike-in_RNaseH" by the GEO depositors, implying
they're already spike-in normalized upstream; STEP 2 does not apply any
further normalization beyond the fold-change pseudocount.

mm10.fa was downloaded from UCSC into 00_raw/ref/mm10/genomes/ specifically
for this analysis's GC-content step (did not exist in the repo before).

Run in order (each step reads only what the previous one wrote, so any step
can be re-run standalone once its inputs exist):

01_multiBigwigSummary_matrix.sh
Genome-wide 1000bp-bin matrix (deeptools multiBigwigSummary) across all 13
tracks. Slow (~30-60+ min, ~2.7M bins x 13 tracks) - run in the background.
Output: 02_intermediate/RNaseH_specificity/matrix.{npz,rawCounts.tab}.

02_classify_rnaseH_sensitivity.py
Averages Ctrl rep1/rep2, computes fold_change = (untreated+pc)/(rnaseH+pc)
(pc = 1st percentile of pooled nonzero signal), classifies each bin as
sensitive / resistant / background (background = untreated signal <= genome
median; sensitive/resistant = above median AND top/bottom fold_change
quartile). Mid-quartile above-background bins are left unclassified/dropped.
Output: 02_intermediate/RNaseH_specificity/rnaseH_sensitivity_classification.bed.

03_delta_track.py
delta_signal = max(untreated - rnaseH, 0) per bin -> bedgraph -> bigwig.
Output: 02_intermediate/RNaseH_specificity/delta_signal.{bedgraph,bw}.

04_stratified_boxplots.py
Per SNS-seq track (pratto ALL rep1-5, POS/NEG rep1, cayrou mean + rep1/2/3),
boxplots of log2 signal across sensitive/resistant/background/shuffled bins
(shuffled = chromosome-matched random bins resampled from the STEP 1 grid,
same count/size as the classified set - see script docstring for why this
approach was used instead of continuous-coordinate bedtools shuffle).
Mann-Whitney U p-values annotated (sensitive-vs-resistant, sensitive-vs-shuffled).
cayrou_rep3 is flagged in its panel title as a likely lower-quality replicate
(weak correlation with rep1/rep2 in the earlier analysis_RIAN_mouse work).
Output: 04_figures/RNaseH_specificity/stratified_signal_boxplots.{png,pdf},
02_intermediate/RNaseH_specificity/step4_group_stats.csv.

05_correlation_analysis.py
Spearman rho of each SNS-seq track vs total untreated signal and vs
delta_signal; GC content per bin via bedtools nuc against mm10.fa; partial
Spearman rho (GC-controlled) via pingouin. bedtools nuc is the slow part
here (genome-wide, a few minutes) and is cached to
02_intermediate/RNaseH_specificity/analyzed_bins.nuc.tab after the first run.
Output: 04_figures/RNaseH_specificity/rnaseH_specificity_correlations.csv.

06_summarize_results.py
Synthesizes 04's step4_group_stats.csv (1kb sensitive/resistant/background
ordering) with 08's multi-resolution correlation table into a per-dataset
verdict. Comparison logic: raw rho_vs_delta vs rho_vs_total is misleading
(delta is a clipped, lower-variance derived quantity that reads lower
regardless of biology), so instead this compares what FRACTION of
rho_vs_total each candidate explanation preserves - fraction_delta =
rho_vs_delta/rho_vs_total (R-loop-sensitivity) vs fraction_gc =
partial_rho_gc_controlled/rho_vs_total (GC bias) - at each of the 4
resolutions, and reports which one dominates and how consistently. pratto_
POS_rep1/NEG_rep1 excluded (see _common.py note). Fast, just reads existing
CSVs.
Output: 04_figures/RNaseH_specificity/summary.txt.

_common.py
Shared helpers (load_matrix, get_gc_content, compute_correlations) used by
both 05 and 08, so the two stay in sync. Not a pipeline step itself.

07_multiresolution_matrix.sh
Reruns STEP 1's binning at 10kb/100kb/1Mb (same 13 tracks, no blacklist) to
check whether the correlation result is stable across scales. Much cheaper
than the primary 1000bp run (10kb has 100x fewer bins, 1Mb 1,000,000x fewer).
Output: 02_intermediate/RNaseH_specificity/multires/matrix_{10kb,100kb,1Mb}.{npz,rawCounts.tab}.

08_multiresolution_correlation.py
Reruns 05's raw + GC-partialled Spearman correlation logic at each of the 3
new resolutions, and combines them with the existing 1kb result (reused from
05's CSV, not recomputed) into one comparison table and a rho-vs-bin-size plot.
Output: 04_figures/RNaseH_specificity/rnaseH_specificity_correlations_multires.{csv,png,pdf}.

09_add_cayrou_rnaseA_control.py
Adds the Cayrou RNase A control (GSM1668882_Control_RNAseA, lifted mm9->mm10
by ../../05_scripts/02_preprocess_ref/11_liftover_mm9_to_mm10_cayrou.sh) as a
new "cayrou_RNaseA_control" column to the existing 1kb/10kb/100kb/1Mb
matrices, WITHOUT recomputing the other 13 tracks (~1 min total vs ~2.5h for
a full 1kb rebuild) - runs multiBigwigSummary on just the one new bigwig at
each resolution and left-merges it in on (chrom, start, end). After running
this, delete the cached analyzed_bins*.nuc.tab files and re-run 05/08/06 to
fold the new track into the correlation results (also added to _common.py's
TRACKS list). Not rerun for 02/03/04 (classification/delta-track/boxplots)
unless separately requested.

10_variance_partitioning.py
More rigorous follow-up to 05/06/08's correlation-ratio approach: fits a
joint two-predictor rank-regression (rank(SNS_signal) ~ rank(GC) +
rank(delta_signal)) per track per bin size, and decomposes R2 via
commonality analysis into unique-to-GC, unique-to-delta(R-loop-sensitive),
and shared/confounded ("common") variance, plus the VIF between GC and
delta_signal. Unlike 06's ratio comparison (which looks at raw/marginal
correlations one at a time and can mistake shared variance for a delta-
specific effect), this puts both predictors in the same model, so
unique_delta only counts variance delta explains that GC cannot. Reuses the
GC/bedtools-nuc caches from 05/08 (run those first). Revises the earlier
"R-loop-sensitivity dominates" conclusion - see conversation/summary for
details: unique_GC clearly dominates at 1kb; by 100kb-1Mb, GC and
delta_signal become collinear enough (VIF 3-4.6) that most explained
variance is "common" (unattributable to either specifically) rather than
clearly R-loop-unique.
Output: 04_figures/RNaseH_specificity/variance_partitioning.{csv,png,pdf}.

11_variance_partitioning_filtered.py
Same commonality analysis as 10, restricted to 7 tracks (drops
cayrou_RNaseA_control, cayrou_rep3, and pratto_ALL_rep4 - a control sample
and two flagged low-quality/anomalous replicates; cayrou_mean is recomputed
from rep1+rep2 only so rep3 doesn't leak in via the average). Separate
script/output (not a modification of 10 or _common.TRACKS) so both the
full-track and filtered results stay available side by side; uses its own
_filtered-suffixed GC/bedtools-nuc caches since the dropna'd bin set differs.
Conclusion unchanged from 10: GC uniquely dominates at 1kb, and GC/delta
become collinear enough by 100kb-1Mb (same VIF as 10, since VIF only depends
on GC vs. delta, not on which SNS-seq tracks are included) that most
explained variance is shared/unattributable rather than clearly R-loop-unique.
Output: 04_figures/RNaseH_specificity/variance_partitioning_filtered.{csv,png,pdf}.

12_rho_vs_total_with_shuffled.py
Simplified/extended view of 08's plot: just the "rho vs total signal" metric
(not vs delta, not GC-partialled), restricted to the 8 individual replicates
(excludes cayrou_mean and cayrou_RNaseA_control - this is a per-replicate
diagnostic), with a permutation-shuffled null added per track per bin size
(values reassigned to random bins, 100 draws, reported as mean+/-SD - a
single shuffle is too noisy at 1Mb's ~2,700 bins to trust as a null point).
Uses the same bin set as 08 (dropna on all original 10 TRACKS) so real_rho
here matches rnaseH_specificity_correlations_multires.csv exactly.
Output: 04_figures/RNaseH_specificity/rho_vs_total_with_shuffled.{csv,png,pdf}.
