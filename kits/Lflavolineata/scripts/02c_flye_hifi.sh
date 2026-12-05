#!/bin/bash -l
# Step 2c. A second contig set: Flye 2.9.6 on the HiFi reads (--pacbio-hifi). Flye merges haplotypes that differ
# little, so it should give one copy of each region even if the reads carry more than two haplotypes; hifiasm assembled
# most sequence 2-4 times (step 3, 7 Nov 2026). Both sets then go through purge_dups (step 2b) and are compared in step 3.
# If the job runs out of time, submit it again: it resumes from Flye's last finished stage.
#$ -N lf02c_flye
#$ -pe smp 16
#$ -l mem=6G
#$ -l h_rt=48:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
require flye samtools seqkit "$HIFI:step 0"
mkdir -p "$BASE/02c_flye"; cd "$BASE/02c_flye"

if [ ! -s flye/assembly.fasta ]; then
  R=""; [ -s flye/params.json ] && R=--resume
  run flye flye --pacbio-hifi "$HIFI" --genome-size $((GENOME_SIZE / 1000000))m --out-dir flye --threads "$THREADS" $R
fi
ln -sf flye/assembly.fasta flye.fa
run samtools samtools faidx flye.fa
run seqkit seqkit stats -a -T flye.fa
# circular contigs (the mitogenome is usually a short circular contig at high coverage)
awk 'NR==1 || $4=="Y"' flye/assembly_info.txt
