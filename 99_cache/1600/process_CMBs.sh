#!/bin/bash

FILE='GSE242131_17618_CMBSs_chr_coord_rank_082923_1.txt'


awk 'NR > 1 {print $0}' GSE242131_17618_CMBSs_chr_coord_rank_082923_1.txt \
|head -1600 | sort -k4,4nr | awk -v OFS="\t" '{print $1, $2, $2+1, "CMB", NR}' | sort -k1,1 -k2,2n> CMBs_top1600.bed