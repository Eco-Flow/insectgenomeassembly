#!/bin/bash -l
# Step 6c. Are the Hi-C-linked telomere-to-telomere joins from step 6b chromosome fusions? Two independent checks:
#   1. HiFi assembly (haplotype_telomeres.py): telomere arrays inside contigs of hap1 and hap2. A hap2 contig carrying an
#      array whose two flanks are two capped hap1 ends is a fusion assembled through on one homologue (the other, hap1,
#      unfused). Each Hi-C-linked capped pair is also looked up in hap2.
#   2. Hi-C (telomere_pairs.py): each capped pair fitted in all four end orientations. h about 1 = joined on both
#      homologues, about 0.5 = on one; gap = unassembled sequence at the junction; balance far from 1 = arms lying side
#      by side rather than a direct join. Reference rows show the same numbers for known adjacent contigs.
#$ -N bj06c_fusion
#$ -pe smp 4
#$ -l mem=4G
#$ -l h_rt=4:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
F=$BASE/06c_fusions; G=$BASE/06b_grouping; H=$BASE/scripts/helpers; mkdir -p "$F"; cd "$F"
HAP2=$BASE/02_hifiasm/$PREFIX.hic.hap2.p_ctg.fa
require minimap2 "$CONTIGS:step 2" "$HAP2:step 2" "$BASE/03_qc/hap2.telomeres.txt:step 3" "$BASE/04_omnic/mapped.pairs.gz:step 4" \
  "$BASE/06_tracks/contigs.telomeres.txt:step 6" "$BASE/06_tracks/contigs.oldchr.bed:step 6" "$G/junctions.tsv:step 6b"

[ -s hap2_vs_hap1.paf ] || run minimap2 minimap2 -x asm5 -t "$THREADS" "$CONTIGS" "$HAP2" > hap2_vs_hap1.paf
python3 "$H/haplotype_telomeres.py" "$BASE/06_tracks/contigs.telomeres.bed" "$BASE/03_qc/hap2.telomeres.bed" hap2_vs_hap1.paf \
    "$G/junctions.tsv" --oldchr "$BASE/06_tracks/contigs.oldchr.bed"
python3 "$H/telomere_pairs.py" "$BASE/04_omnic/mapped.pairs.gz" "$BASE/04_omnic/contigs.genome" "$G/junctions.tsv"
