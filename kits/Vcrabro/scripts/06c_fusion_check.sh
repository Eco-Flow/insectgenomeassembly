#!/bin/bash -l
# Step 6c. Are the Hi-C-linked telomere-to-telomere joins from step 6b chromosome fusions? Hi-C check (telomere_pairs.py):
# each capped pair fitted in all four end orientations. h about 1 = joined on both homologues, about 0.5 = on one;
# gap = unassembled sequence at the junction; balance far from 1 = arms lying side by side rather than a direct join.
# Reference rows show the same numbers for known adjacent contigs.
# The B. juncea kit also looks for each fusion assembled through on the second haplotype (hifiasm hap2). This kit uses
# the P. dominula / L. flavolineata script without it, so the DToL runs follow the same rules as those two; hap2 is in
# 02_hifiasm if a junction needs it, and reads spanning a junction can stand in for it (step 1b).
#$ -N vc06c_fusion
#$ -pe smp 4
#$ -l mem=4G
#$ -l h_rt=4:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
F=$BASE/06c_fusions; G=$BASE/06b_grouping; H=$BASE/scripts/helpers; mkdir -p "$F"; cd "$F"
require "$BASE/04_omnic/mapped.pairs.gz:step 4" "$BASE/04_omnic/contigs.genome:step 4" "$G/junctions.tsv:step 6b"

python3 "$H/telomere_pairs.py" "$BASE/04_omnic/mapped.pairs.gz" "$BASE/04_omnic/contigs.genome" "$G/junctions.tsv"
