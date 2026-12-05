#!/bin/bash -l
# Step 4. Map the Hi-C reads (Arima v2 here; files and folders keep the other kits' Omni-C names) to the chosen
# contigs ($CONTIGS in config.sh, set after step 3). Dovetail's recipe (bwa mem -5SP -T0 + pairtools), with bwa-mem2,
# as in the other kits: it needs no restriction sites, so it suits Arima too. Duplicates are removed.
# Output: name-sorted BAM for YaHS.
#$ -N vc04_omnic
#$ -pe smp 8
#$ -l mem=6G
#$ -l h_rt=24:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
[ -n "$CONTIGS" ] || { echo "Set CONTIGS in config.sh first (README: the step 3 rule)"; exit 1; }
cd "$BASE/04_omnic"
require samtools bwa-mem2 pairtools "$CONTIGS:step 2" "$HIC1:step 0" "$HIC2:step 0"
T=$BASE/04_omnic/tmp; mkdir -p "$T"   # sort space on Scratch (a large tmpfs request makes the job wait much longer)

ln -sf "$CONTIGS" contigs.fa
[ -s contigs.fa.fai ] || run samtools samtools faidx contigs.fa
cut -f1,2 contigs.fa.fai > contigs.genome
[ -s contigs.fa.bwt.2bit.64 ] || run bwa-mem2 bwa-mem2 index contigs.fa

run bwa-mem2 bwa-mem2 mem -5SP -T0 -t "$THREADS" contigs.fa "$HIC1" "$HIC2" \
 | run pairtools pairtools parse --min-mapq 40 --walks-policy 5unique --max-inter-align-gap 30 \
       --nproc-in 4 --nproc-out 4 --chroms-path contigs.genome \
 | run pairtools pairtools sort --nproc 8 --tmpdir "$T" \
 | run pairtools pairtools dedup --nproc-in 4 --nproc-out 4 --output-stats dedup.stats.txt \
 | run pairtools pairtools split --nproc-in 4 --nproc-out 4 --output-pairs mapped.pairs.gz --output-sam mapped.sam

run samtools samtools sort -n -@ 8 -m 3G -T "$T/nsort" -o omnic_namesorted.bam mapped.sam
rm -rf mapped.sam "$T"
grep -E "^total|^total_mapped|^total_dups|^cis[[:space:]]|^trans|^cis_10kb\+" dedup.stats.txt || true   # cis_10kb+ should be well above ~20%
