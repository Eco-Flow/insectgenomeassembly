#!/bin/bash -l
# Step 1b (runs alongside steps 1-2). Read-level evidence for the curation decisions:
#  - head-to-head telomere junctions (G then C) in single reads: what a real chromosome fusion looks like. The old
#    assembly has 18 telomere arrays inside chromosomes, all at scaffolding gaps (Reassembly_2026-10/other_species_telomeres);
#  - interstitial candidates: arrays with >= 2 kb of other sequence on both sides in one read;
#  - telomere length per chromosome end (13 chromosomes, 26 ends).
# No satellite is known in L. flavolineata, so the satellite columns read 0.
# The telomeric reads are then mapped to the old assembly to see where each class anchors.
#$ -N lf01b_telreads
#$ -pe smp 2
#$ -l mem=4G
#$ -l h_rt=8:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
mkdir -p "$BASE/01_kmers/telomere_reads" && cd "$BASE/01_kmers/telomere_reads"
require minimap2 "$HIFI:step 0" "$BASE/03_qc/old_assembly.fa:step 0"

python3 "$BASE/scripts/helpers/telomere_satellite_reads.py" "$HIFI" none Lflav_telo --motif "$TELO_G" --genome-size "$GENOME_SIZE" --ends 26
run minimap2 minimap2 -x map-hifi -t "$THREADS" --secondary=no "$BASE/03_qc/old_assembly.fa" Lflav_telo.telo_reads.fa > telo_reads_vs_old.paf
# reads per class and where they anchor (columns: read, class, scaffold, start)
awk 'NR==FNR{cls[$1]=$9; next} {print $1"\t"cls[$1]"\t"$6"\t"$8}' FS='\t' Lflav_telo.reads.tsv FS='\t' telo_reads_vs_old.paf \
  | sort -u -k1,1 > telo_reads_anchor.tsv
cut -f2 telo_reads_anchor.tsv | sort | uniq -c
