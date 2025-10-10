clusterBed -d 5000 -i ../../../../origin-locations/FORKseq.inits.midpoints.roman.sorted.sorted.bed | bedtools groupby -i - -grp 4 -opCols 1,2,3,4 -ops distinct,mean,mean,count | sort -k5,5nr | awk 'OFS="\t" {print $2,int($3),int($4),"cluster_"NR,$5,"+"}' > FORK.initiation-zone.weighted-center.mean.bed

clusterBed -d 5000 -i ../../../../origin-locations/FORKseq.inits.midpoints.roman.sorted.sorted.bed | bedtools groupby -i - -grp 4 -opCols 1,2,3,4 -ops distinct,median,median,count | sort -k5,5nr | awk 'OFS="\t" {print $2,int($3),int($4),"cluster_"NR,$5,"+"}' > FORK.initiation-zone.weighted-center.median.bed


