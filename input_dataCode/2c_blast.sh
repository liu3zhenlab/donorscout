#!/bin/bash
donor_db=../../00_ref/blast+/pBV367.donor.dna
genome_blast_db=../../00_ref/blast+/LpKY97v1

outfmt="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"

# the donor use P27 promoter that hits chr2 at 566157-566637

for fas in ../*LpKY97*fasta; do
	prefix=`basename $fas | sed 's/.fasta//'`
	# align to the donor
	# 790 to 1270 are P27 promoter
	blastn -query $fas -db $donor_db -outfmt "$outfmt" \
		| awk '$3>99 && $4>50' \
		| awk '!($9<$10 && $9>=790 && $10<=1270) && !($10<$9 && $10>=790 && $9<=1270)' \
		> $prefix.b2donor
	head $prefix.b2donor | cut -f 1 | sort | uniq > $prefix.b2donor.tophit	
	nhit=`wc -l $prefix.b2donor.tophit | sed 's/ .*//'`
	if [ $nhit -gt 0 ]; then
		seqtk subseq $fas $prefix.b2donor.tophit >  $prefix.b2donor.tophit.fasta
		# align to the genome
		# filter and avoid the P27 hit on chr2
		blastn -query $prefix.b2donor.tophit.fasta -db $genome_blast_db -outfmt 6 \
			| awk '$3>99 && $4>500' \
			> $prefix.b2donor.tophit2genome
		rm $prefix.b2donor.tophit.fasta
	fi
	# cleanup
	#rm $prefix.b2donor
	rm $prefix.b2donor.tophit
done

