#!/bin/bash -l
# Step 1b (runs alongside steps 1-2). Read-level evidence for the curation decisions:
#  - head-to-head telomere junctions (G then C) in single reads: real chromosome fusions, versus the 9 G|gap|C
#    scaffold joins in the old assembly;
#  - telomere next to the 296-bp satellite in single reads (is the satellite ever subtelomeric?);
#  - telomere length per chromosome end.
# The telomeric reads are then mapped to the old assembly to see where each class anchors.
#$ -N bj01b_telreads
#$ -pe smp 2
#$ -l mem=4G
#$ -l h_rt=8:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
mkdir -p "$BASE/01_kmers/telomere_reads" && cd "$BASE/01_kmers/telomere_reads"
require minimap2 "$HIFI:step 0" "$SAT:part of the kit, in reference/; copy the kit to Myriad again" "$BASE/03_qc/old_assembly.fa:step 0"

python3 "$BASE/scripts/helpers/telomere_satellite_reads.py" "$HIFI" "$SAT" Bjuncea_telo --genome-size 280000000 --ends 78
run minimap2 minimap2 -x map-hifi -t "$THREADS" --secondary=no "$BASE/03_qc/old_assembly.fa" Bjuncea_telo.telo_reads.fa > telo_reads_vs_old.paf
# reads per class and where they anchor (columns: read, class, scaffold, start)
awk 'NR==FNR{cls[$1]=$9; next} {print $1"\t"cls[$1]"\t"$6"\t"$8}' FS='\t' Bjuncea_telo.reads.tsv FS='\t' telo_reads_vs_old.paf \
  | sort -u -k1,1 > telo_reads_anchor.tsv
cut -f2 telo_reads_anchor.tsv | sort | uniq -c
