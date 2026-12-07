Reusable, general tools to do simple tasks.

liftover_sacCer1_to_sacCer3.sh
Lifts a single sacCer1 .bed file to sacCer3 using UCSC liftOver (chain cached in 99_cache).

liftover_wig_to_bigwig.sh
Generic wig -> bigWig liftover helper. Converts a variableStep/fixedStep wig to
bedGraph, runs UCSC liftOver against a supplied chain file, clips to the target
chrom.sizes, resolves any overlaps, and writes a sorted bigWig.
Usage: liftover_wig_to_bigwig.sh input.wig chain.gz target.chrom.sizes output.bw

average_bigwigs.sh
Generic replicate-averaging helper. Bins N (>=2) bigwigs together with deeptools
multiBigwigSummary, takes the equal-weighted mean per bin (skipping nan bins), and
writes a sorted bigWig.
Usage: average_bigwigs.sh binSize chrom.sizes output.bw bw1 bw2 [bw3 ...]