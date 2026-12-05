#!/bin/bash -l
# Step 6d. Contact maps of the Hi-C-linked telomere-capped pairs (from step 6c), beside known adjacent contigs and
# between-chromosome telomere pairs, so the shape of each link can be seen: a direct join, the two arms of one chromosome
# (joined at the other ends), or two chromosome ends that only meet in the nucleus. See pair_heatmaps.py for what to look for.
#$ -N vg06d_heatmaps
#$ -pe smp 1
#$ -l mem=8G
#$ -l h_rt=2:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
D=$BASE/06d_heatmaps; mkdir -p "$D"; cd "$D"
require "$BASE/04_omnic/mapped.pairs.gz:step 4" "$BASE/06_tracks/contigs.telomeres.txt:step 6" "$BASE/06b_grouping/junctions.tsv:step 6b" \
  "$BASE/06c_fusions/telomere_pairs.tsv:step 6c"
python3 "$BASE/scripts/helpers/pair_heatmaps.py" "$BASE/04_omnic/mapped.pairs.gz" "$BASE/04_omnic/contigs.genome" \
    "$BASE/06c_fusions/telomere_pairs.tsv" "$BASE/06b_grouping/junctions.tsv" --telomeres "$BASE/06_tracks/contigs.telomeres.bed"
