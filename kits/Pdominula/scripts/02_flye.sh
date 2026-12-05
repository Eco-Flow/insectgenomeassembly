#!/bin/bash -l
# Step 2. Contig assembly from the CLR subreads with Flye 2.9.6 (hifiasm needs HiFi; the old assembly used wtdbg2, whose
# contigs kept 3 telomere-capped ends of 214 although the reads carry the repeat: 257 of the first 100,000 subreads).
#   a) reads: the longest subread of each ZMW, then the longest of those up to TARGET_COV x GENOME_SIZE
#      (helpers/longest_subreads.py; two passes over the 36 GB file)
#   b) Flye --pacbio-raw, no scaffolding (Hi-C does that, step 5). Flye polishes with the same reads.
# Resources: a whole standard Myriad node (type D: 36 cores, 160 GB usable, i.e. at most 4.4 GB per core) for the
# 48 h limit on jobs of 2-36 cores; 36 x 5 GB for 72 h was refused by Myriad (7 Nov 2026).
# If the job runs out of time, submit it again: it resumes from Flye's last finished stage.
# Then: qsub scripts/02b_purge_dups.sh
#$ -N pd02_flye
#$ -pe smp 36
#$ -l mem=4G
#$ -l h_rt=48:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
cd "$BASE/02_flye"
require flye samtools seqkit "$CLR:step 0"

if [ ! -s longest_subreads.txt ]; then
  python3 "$BASE/scripts/helpers/longest_subreads.py" "$CLR" "$CLR_SEL.tmp" --target-bases $((GENOME_SIZE * TARGET_COV)) \
    > longest_subreads.tmp && mv "$CLR_SEL.tmp" "$CLR_SEL" && mv longest_subreads.tmp longest_subreads.txt
fi
cat longest_subreads.txt

R=""; [ -s flye/params.json ] && R=--resume
run flye flye --pacbio-raw "$CLR_SEL" --genome-size $((GENOME_SIZE / 1000000))m --out-dir flye --threads "$THREADS" $R
ln -sf flye/assembly.fasta flye.fa
run samtools samtools faidx flye.fa
run seqkit seqkit stats -a -T flye.fa
# circular contigs (the mitogenome is usually a short circular contig at very high coverage)
awk 'NR==1 || $4=="Y"' flye/assembly_info.txt
