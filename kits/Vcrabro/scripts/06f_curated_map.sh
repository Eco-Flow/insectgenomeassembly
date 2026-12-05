#!/bin/bash -l
# Step 6f. Contact map of the curated layout from step 6e, with the layout built in, so it can be checked in the Juicebox
# web app (which has no assembly tools) as well as the desktop. Same form as out_JBAT.hic: one sequence called
# "assembly", the chromosomes in layout order (largest first, each followed by its unlocalized pieces, then the unplaced).
# Tracks for it: curated_JBAT.*.bed, including curated_JBAT.curated.scaffolds.bed, which names each chromosome (G01 = 6b
# group 1; final chr numbers come in step 7).
# In the desktop, curated_JBAT.hic + curated_JBAT.assembly can also be the starting point for review edits.
#$ -N vc06f_map
#$ -pe smp 8
#$ -l mem=8G
#$ -l h_rt=4:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
E=$BASE/06e_curated; S=$BASE/06_tracks; Y=$BASE/05_yahs; C=$BASE/04_omnic/contigs.fa
require yahs juicertools "$E/curated.agp:step 6e" "$Y/yahs.bin:step 5" "$C.fai:step 4"
cd "$E"
export SINGULARITYENV__JAVA_OPTIONS="-Xmx56g" APPTAINERENV__JAVA_OPTIONS="-Xmx56g"

run yahs juicer pre -a -o curated_JBAT "$Y/yahs.bin" curated.agp "$C.fai" > curated_JBAT.log 2>&1
grep PRE_C_SIZE curated_JBAT.log | awk '{print $2" "$3}' > curated_JBAT.chrom.sizes
# -n: no normalisation. juicer_tools 2.x crashes computing genome-wide norms for a one-sequence map, after writing the
# .hic; JBAT maps are viewed unnormalised anyway
run juicertools juicer_tools pre -n curated_JBAT.txt curated_JBAT.hic curated_JBAT.chrom.sizes
rm -f curated_JBAT.txt

# tracks: telomeres, satellite, 6b groups, old chromosomes, and the curated scaffold of each contig piece
awk -F'\t' -v OFS='\t' '!/^#/ && $5=="W"{print $6, $7-1, $8, $1, 0, "+"}' curated.agp > curated.scaffolds.bed
python3 "$BASE/scripts/helpers/jbat_tracks.py" curated_JBAT.assembly "$S/contigs.telomeres.bed" "$S/contigs.satellite.bed" \
    "$BASE/06b_grouping/grouping.groups.bed" "$S/contigs.oldchr.bed" curated.scaffolds.bed \
    --liftover curated_JBAT.liftover.agp --out-prefix curated_JBAT
ls -lh curated_JBAT.hic curated_JBAT.assembly
