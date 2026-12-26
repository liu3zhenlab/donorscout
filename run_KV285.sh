#!/bin/bash
# Runs or resumes KV285. Keep it alive in tmux; the work itself runs as SLURM jobs.
D=/homes/liu3zhen/scripts2/donorscout
$D/env/bin/donorscout run $D/run_KV285_v0.5 --slurm \
  --ref $D/input_dataCode/ref.fasta --donor $D/input_dataCode/donor.fasta --grna $D/input_dataCode/0_gRNA.fasta \
  --r1 $D/input_dataCode/KV285_1.fq.gz --r2 $D/input_dataCode/KV285_2.fq.gz --prefix KV285 "$@"
