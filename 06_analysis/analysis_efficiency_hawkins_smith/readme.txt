2026-07-16 (created); restructured 2026-07-18 into two parallel sub-analyses.

I created this analysis folder (and accompanying sacCer1/published/2013_hawkins) in response to reviewer 1 comment:

"In Fig. 3B, since SNS-seq detect fired origins, an overlap of iSNS rep 1 and iSNS rep 2 peaks with confirmed origins from OriDB that are also early and efficient origins may yield a higher percentage of overlap."

The hawkins/Nieduszynski paper (mmc2.xlsx) deep sequenced synchronized yeast and provides genome-wide, quantitative measurements of both replication timing (T50) and firing efficiency for essentially all annotated origins. The same supplementary table also includes a second, independently-derived origin efficiency metric compiled from Smith and Whitehouse's Okazaki fragment sequencing (Nature 2012), included by Hawkins et al. for comparison against their own values.

This folder now contains two parallel, identically-structured sub-analyses, one per efficiency metric, so they stay easy to tell apart:

- hawkins_timecourse/  - efficiency = "Time-course efficiency" column (mmc2.xlsx), origin efficiency inferred from replication time-course data (Hawkins et al. 2013).
- smith_okazaki/       - efficiency = "Okazaki efficiency" column (mmc2.xlsx), origin efficiency inferred from Okazaki fragment sequencing (Smith and Whitehouse, Nature 2012).

Each sub-analysis folder has the same structure:
  liftover_sacCer1_to_sacCer3/  - extracts efficiency values from mmc2.xlsx (smith_okazaki only; hawkins_timecourse's efficiency_sacCer1.tsv was extracted manually, see below), lifts sacCer1 coordinates to sacCer3, and matches efficiencies to confirmed ARS/oriDB ranges by overlap.
  efficiency_quartiles/         - splits the matched origins into 4 equal-count efficiency quartiles (Q1 = lowest, Q4 = highest) as midpoint BED files, plus efficiency_quartile_ranges.tsv.
  heatmaps/                     - generate_heatmaps_referencepoint.sh runs computeMatrix/plotHeatmap/plotProfile with the four quartile BED files as RFILEs, writing to 04_figures/heatmap_SNSoverORI_efficiencyQuartiles/<hawkins_timecourse|smith_okazaki>/ and 02_intermediate/matrices_SNSoverORI_efficiencyQuartiles/<hawkins_timecourse|smith_okazaki>/.

hawkins_timecourse/liftover_sacCer1_to_sacCer3/efficiency_sacCer1.tsv provenance (original, pre-restructuring note):
The efficiency values were first extracted from the excel supplementary data from the hawkins publication as follows: by manually copying the data from the excel, then $echo "<ctrl+v>"|cut -f1,2,6>efficiency.tsv
The three retained columns in efficiency.tsv are:
Chromosome	Position	Time-course_efficiency

Note: on 2026-07-17 the heatmaps/generate_heatmaps_referencepoint.sh RFILE1-4 order was accidentally reversed (Q4,Q3,Q2,Q1) while --regionsLabel stayed Q1,Q2,Q3,Q4, and re-run in that state. The resulting figures (archived under 04_figures/.../hawkins_timecourse/_archived_mislabeled_RFILEorder_2026-07-17/) have their quartile labels swapped: the panel labeled "Q1" actually shows Q4 (highest-efficiency) origins and vice versa. Fixed 2026-07-18; re-run the script to get correctly-labeled figures.
