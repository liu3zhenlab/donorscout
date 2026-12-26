#!/bin/bash

### input ###
main=KV285

# asm
asm=../KV285_LpKY97_rG418_1.fasta

# ref
ref=../../00_ref/LpKY97v1.fasta

# donor
donor=../../00_ref/pBV367.donor.dna.fas

# target
genome=LpKY97v1
target_chr=mini1
target_start=472000 # -1kb; 0-based
target_end=479000 # +1kb; 1-based

# gRNA positio
# grna_start=(478688 489999)
# 478699 478718
# 476338 476357
grna_start=(476338 478699)
grna_end=(476357 478718)

# chimeric contig(s)
hit=KV285_LpKY97_rG418_1.b2donor.tophit2genome
chimctg=${main}.chimeric.contigs.fasta
# query
cut -f 1 $hit | sort | uniq > ${main}_contigs
seqtk subseq $asm ${main}_contigs | \
	awk '/^>/{print ">chimctg_" ++i; next} {print}' \
	> $chimctg

# split to one sequence per file
chimctg_prefix=${main}_chimctg
perl ~/scripts/fasta/split.fasta.pl --prefix $chimctg_prefix $chimctg

rm ${main}_contigs
rm $chimctg

### RUN ###
# generate target sequences:
target_bed=${main}_target.bed
target_fasta=${main}_target.fasta
target_name=$genome"_"$target_chr":"$target_start"-"$target_end
echo -e $target_chr"\t"$target_start"\t"$target_end"\t"$target_name"\t.\t+" > $target_bed
bedtools getfasta -nameOnly -fi $ref -bed $target_bed -fo $target_fasta

# generate gRNA BED:
grna_bed=${main}_grna.bed
if [ -f $grna_bed ]; then
	rm $grna_bed
fi
for i in `seq ${#grna_start[@]}`; do
	i=`expr $i - 1`
	adj_grna_start=`expr ${grna_start[$i]} - $target_start - 1`
	adj_grna_end=`expr ${grna_end[$i]} - $target_start`
	echo -e $target_name"\t"$adj_grna_start"\t"$adj_grna_end"\tgRNA_"$i"\t0.2\t+\torange" >> $grna_bed
done

# homostack and highlight gRNA
for echimctg in $chimctg_prefix*; do
	input=$input" --seq $target_fasta --annot $grna_bed --seq $echimctg --annot none --seq $donor --annot none"
done

echo $input

# plot
perl ~/scripts2/homotools/homostack \
	$input \
	--match 50 \
	--identity 90 \
	--prefix $main \
	--title $main

# cleanup
rm $target_bed
#rm $target_fasta
#rm $grna_bed
#rm $chimctg_prefix*
