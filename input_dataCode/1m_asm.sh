#!/bin/bash
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=3-00:00:00

. "/homes/liu3zhen/anaconda2021/etc/profile.d/conda.sh"
export PATH="/homes/liu3zhen/anaconda2021/bin:$PATH"
conda activate spades

fq1=$1
fq2=`echo $fq1 | sed 's/R1.pair/R2.pair/g'`
out=`basename $fq1 | sed 's/.R1.pair.fq//g'`
echo $out

# assembly
spades.py -t 32 -m 64 -1 $fq1 -2 $fq2 --isolate -o $out

if [ -f ${out}/contigs.fasta ]; then
    cp ${out}/contigs.fasta ${out}.fasta
fi
    
# clean up
rm -rf ${out}

