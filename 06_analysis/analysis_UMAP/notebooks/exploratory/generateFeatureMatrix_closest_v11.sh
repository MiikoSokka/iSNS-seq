#!/bin/bash


REFDIR=/Users/miikosokka/Library/CloudStorage/Dropbox/gerbi/sequencing/lane-3/data/ref_genome
FASTAFILE="$REFDIR"/sacCer3.fa

G4MOTIFS=/Users/miikosokka/Library/CloudStorage/Dropbox/gerbi/sequencing/lane-3/data/analysis_G4_capra_2010/data/sacCer3_G4motifs.noM.sorted.bed
cut -f1-3 "$REFDIR"/ARS_oridb_sacCer3_confirmed.sorted.bed > ARS_temp
ARSORIGINS=ARS_temp

PEAKSDIR1=/Users/miikosokka/Library/CloudStorage/Dropbox/gerbi/sequencing/lane-3/data/peakcall_macs2_replicates_noscaling/macs2_peaks_q0.05
PEAKSDIR2=/Users/miikosokka/Library/CloudStorage/Dropbox/gerbi/sequencing/lane-3/data/otherdata_ORC/macs3_peaks_q0.5
PEAKSDIR3=/Users/miikosokka/Library/CloudStorage/Dropbox/gerbi/sequencing/lane-3/data/analysis_originsense_equalized/data

SAMPLES=(
	"$PEAKSDIR1"/MSL3_02_peaks.narrowPeak
	"$PEAKSDIR1"/MSL3_08_peaks.narrowPeak
	"$PEAKSDIR1"/MSL3_03_peaks.narrowPeak
	"$PEAKSDIR1"/MSL3_09_peaks.narrowPeak)


# Narrowpeak: 1chrom|2chromStart|3chromEnd|4name|5score|6strand|7signalValue|8pValue|9qValue|10peak


##### Features list from sacCer3.ensGene.gtf annotations file and G4

# Get the "pre-bed" file format regions (without feature IDs), chr–start–end–strand
cut -f1,3,4,5,7 "$REFDIR"/sacCer3.ensGene.gtf > temp1

# Get the feature names
cut -f9 "$REFDIR"/sacCer3.ensGene.gtf |cut -d ";" -f2 | cut -d "_" -f3 | sed 's/\"//g' > temp2

# Merge the two temp files and make it to BED6 format (chrom|chromStart|chromEnd|name|score|strand)
# Remove transcripts that don't have a class (including retrotransposons) using awk '$6!=""'
paste temp1 temp2 | grep -Ev '5UTR|exon|CDS|start_codon|stop_codon' | awk '$6!=""' |\
awk 'BEGIN {OFS="\t"} {name = $2"_"$6; print $1, $3, $4, name, ".", $5}' | sort -k1,1 -k2,2n > ensGene.v101_features.bed

# Get the TSS and TES
grep "transcript_mRNA" ensGene.v101_features.bed | awk 'OFS="\t" { print $1, $2, $2+1, $4"_TSS", $5, $6 }' > mRNA_TSS_temp.bed
grep "transcript_mRNA" ensGene.v101_features.bed | awk 'OFS="\t" { print $1, $3, $3+1, $4"_TES", $5, $6 }' > mRNA_TES_temp.bed

# Get ensGene features without transcript_mRNA
grep -v "transcript_mRNA" ensGene.v101_features.bed > ensGene.v101_features_woTranscriptmRNA_temp.bed

# Catenate and sort G4 motifs and ORIgins
awk 'OFS="\t" {print $0, "ARS", ".", "."}' "$ARSORIGINS" | cat "$G4MOTIFS" ensGene.v101_features_woTranscriptmRNA_temp.bed mRNA_TSS_temp.bed mRNA_TES_temp.bed - | sort -k1,1 -k2,2n > features_all.bed


# Get the intersect

for sample in ${SAMPLES[@]}; do

	# Get basename
	basename=$(basename "${sample}" _peaks.narrowPeak)

	printf "Processing "$basename"\n"	

	# Count the GC content and store it in a temp1 file, column $11 (results in narrowpeak + 1)
	nucBed -fi "$FASTAFILE" -bed "${sample}" | cut -f1-10,12 | tail -n +2 | \
	awk 'BEGIN {OFS="\t"} {summit = $2 + $10; print $1, summit, summit + 1, $4, $9, $2, $3, $11}' > temp_"$basename"

		
	# Generate header
	header="chrom\tpeak_start\tpeak_end\tpeak_name\tqValue\tGC_pct\tfeature_name\tfeature_distance"

	# Use the peak summit from the NarrowPeak file to define the closest feature, report only the first (need to retain constant order and number of lines)
	# Modify the input temp1 (narrowpeak + GC%) file to include only columns that are needed:
	# Input a col order (col numbers after awk, 8 total): $1 chrom, $2 summit_start, $3 summit_end, $4 peak_name, $5 qValue, $6 peak_start, $7 peak_end, $8 GC_pct
	# Input b col order (col numbers after closestBed, 8+6+1=15 total): $9 chrom, $10 feature_start, $11 feature_end, $12 feature_name, $13 score, $14 strand, #15 closest_distance
	# Output col order: $1 chrom, $2 peak_start, $3 peak_end, $4 peak_name, $5 qValue, $6 GC_pct, $7 feature_name, $18 feature_distance
	closestBed -d -t all \
	-a temp_"$basename" \
	-b features_all.bed | \
	awk -v header="$header" 'BEGIN {OFS="\t"; print header} {print $1, $2, $3, $4, $5, $8, $12, $15}' > "$basename"_featureMatrix.tsv
# awk -v header="$header" 'BEGIN {OFS="\t"; print header} {print $1, $6, $7, $4, $5, $8, $12, $15}' > "$basename"_featureMatrix.tsv
done
rm *temp*

printf "\nAll feature matrices generated.\n\n"

echo "The following counts are found in the 'feature_name' field:"
awk '{
    # Increment the count for each unique string in the fourth column
    count[$4]++
}
END {
    # Print counts for each unique string
    for (key in count) {
        print key ": " count[key]
    }
}' features_all.bed


