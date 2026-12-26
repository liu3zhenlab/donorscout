#!/bin/bash

ncpu=$SLURM_CPUS_PER_TASK

infq1=$1
infq2=`echo $1 | sed 's/_1.fq.gz/_2.fq.gz/' | sed 's/_R1.fq.gz/_R2.fq.gz/' | sed 's/_R1.fastq.gz/_R2.fastq.gz/'`

prefix=`basename $infq1 | sed 's/_1.fq.gz//' | sed 's/_R1.fq.gz//' | sed 's/_R1.fastq.gz//'`

fastp -i $infq1 \
	-I $infq2 \
	-o ${prefix}_c1.fq.gz \
	-O ${prefix}_c2.fq.gz \
	--json ${prefix}.json \
	--html ${prefix}.html \
	--thread $ncpu \
	2>${prefix}.log

