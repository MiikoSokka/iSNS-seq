clusterBed -d 5000 -i ../FORKseq.inits.midpoints.roman.sorted.sorted.bed | bedtools groupby -i - -grp 4 -opCols 1,2,3,4 -ops distinct,min,max,count | sort -k5,5nr | awk 'OFS="\t" {print $2,$3,$4,"cluster_"NR,$5,"+"}' > FORK.inits.midpoints.clustered-initiationzones.bed 


awk 'OFS="\t" {M=($2+$3)/2 ; MID=int(M+0.5); print $1, MID, MID+1, $4,$5,$6}' FORK.inits.midpoints.clustered-initiationzones.bed > FORK.inits.midpoints.clustered-initiationzones.midpoints.bed
