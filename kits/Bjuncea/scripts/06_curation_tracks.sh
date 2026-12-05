#!/bin/bash -l
# Step 6. Annotation tracks for manual curation, in Juicebox "assembly" coordinates (the out_JBAT.hic map):
#   telomere arrays (with the direction they point), 296-bp satellite arrays, contig names/boundaries, and where each
#   contig sat in the old assembly (old chromosome; a guide only - the Hi-C map decides, and the old map has known errors).
# Load them in Juicebox (File > Load Map: out_JBAT.hic; Assembly > Import Map Assembly: out_JBAT.assembly;
# then Show Annotation Panel > 1D annotations > Add Local: the .bed files).
#$ -N bj06_tracks
#$ -pe smp 4
#$ -l mem=4G
#$ -l h_rt=12:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
cd "$BASE/06_tracks"
C=$BASE/04_omnic/contigs.fa
require trf minimap2 "$C:step 4" "$BASE/03_qc/old_assembly.fa:step 0" "$BASE/05_yahs/yahs_scaffolds_final.agp:step 5" \
  "$BASE/05_yahs/out_JBAT.assembly:step 5"

python3 "$BASE/scripts/helpers/contig_telomeres.py" "$C" "$TELO_G" --bed contigs.telomeres.bed > contigs.telomeres.txt
[ -s contigs.trf.txt ] || run trf trf "$C" 2 7 7 80 10 50 2000 -l 10 -h -ngs > contigs.trf.txt
python3 "$BASE/scripts/helpers/trf_satellite_bed.py" contigs.trf.txt > contigs.satellite.bed
[ -s contigs_vs_old.paf ] || run minimap2 minimap2 -x asm5 -t "$THREADS" "$BASE/03_qc/old_assembly.fa" "$C" > contigs_vs_old.paf
python3 "$BASE/scripts/helpers/old_chrom_track.py" contigs_vs_old.paf --agp "$BASE/05_yahs/yahs_scaffolds_final.agp" \
    --bed contigs.oldchr.bed --prefix old_vs_new
python3 "$BASE/scripts/helpers/jbat_tracks.py" "$BASE/05_yahs/out_JBAT.assembly" \
    contigs.telomeres.bed contigs.satellite.bed contigs.oldchr.bed --out-prefix JBAT
ls -l JBAT.*.bed
