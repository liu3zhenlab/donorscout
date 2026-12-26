#!/bin/bash
genome_blast_db=LpKY97v1
blastn -query 0_gRNA.fasta -db $genome_blast_db -outfmt 6 -word_size 15 
