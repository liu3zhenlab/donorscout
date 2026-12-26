#!/bin/bash
# Runs or resumes KV297. Keep it alive in tmux; the work itself runs as SLURM jobs.
D=/homes/liu3zhen/scripts2/donorscout
$D/env/bin/donorscout run $D/run_KV297_v0.5 --slurm \
  --ref $D/input_dataCode/ref.fasta --donor $D/input_dataCode/donor.fasta --grna $D/input_dataCode/0_gRNA.fasta \
  --r1 $D/input_dataCode/KV297_1.fq.gz --r2 $D/input_dataCode/KV297_2.fq.gz --prefix KV297 "$@"
