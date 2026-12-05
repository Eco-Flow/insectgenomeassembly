#!/bin/bash -l
# Step 6. Annotation tracks for curation, in Juicebox "assembly" coordinates (the out_JBAT.hic map): telomere arrays (with
# the direction they point), contig names/boundaries, and where each contig sat in the old assembly (old chromosome; a
# guide only - the Hi-C map decides, and the old map has known errors: Reassembly_2026-10/other_species_telomeres).
# Satellite: contigs.trf_periods.tsv lists the tandem-repeat periods by total length in arrays >= 2 kb (TRF reports some
# regions at several periods, so totals overlap). If one period dominates, SAT_RANGES in config.sh gives it a satellite
# track (rule: the top period and two to four times it, each +-3%), used as B. juncea's 296-bp satellite is (6b skips
# satellite contigs in grouping; 6e flags satellite at joins). P. dominula, 10 Nov 2026: 169 bp, sat169. With SAT_RANGES
# empty, contigs.satellite.bed is left empty.
# Load them in Juicebox (File > Load Map: out_JBAT.hic; Assembly > Import Map Assembly: out_JBAT.assembly;
# then Show Annotation Panel > 1D annotations > Add Local: the .bed files).
#$ -N pd06_tracks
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
# tandem-repeat periods by total length in arrays >= 2 kb (header first; sorting used to push it off the table)
{ printf 'period\tarrays_>=2kb\ttotal_bp\n'
  awk '!/^@/ && NF > 3 && $2 - $1 + 1 >= 2000 {bp[$3] += $2 - $1 + 1; n[$3]++}
       END {for (p in bp) print p "\t" n[p] "\t" bp[p]}' contigs.trf.txt | sort -t$'\t' -k3,3nr | head -30; } > contigs.trf_periods.tsv
# satellite track: arrays of the satellite set in config.sh (SAT_RANGES), or an empty track if none is set
if [ -n "${SAT_RANGES:-}" ]; then
  python3 "$BASE/scripts/helpers/trf_satellite_bed.py" contigs.trf.txt --ranges "$SAT_RANGES" --name "$SAT_NAME" > contigs.satellite.bed
  echo "satellite $SAT_NAME ($SAT_RANGES bp): $(wc -l < contigs.satellite.bed) arrays, $(awk '{s+=$3-$2} END{printf "%.2f", s/1e6}' contigs.satellite.bed) Mb"
else
  : > contigs.satellite.bed
fi
head -11 contigs.trf_periods.tsv
[ -s contigs_vs_old.paf ] || run minimap2 minimap2 -x asm5 -t "$THREADS" "$BASE/03_qc/old_assembly.fa" "$C" > contigs_vs_old.paf
python3 "$BASE/scripts/helpers/old_chrom_track.py" contigs_vs_old.paf --agp "$BASE/05_yahs/yahs_scaffolds_final.agp" \
    --bed contigs.oldchr.bed --prefix old_vs_new
python3 "$BASE/scripts/helpers/jbat_tracks.py" "$BASE/05_yahs/out_JBAT.assembly" \
    contigs.telomeres.bed contigs.satellite.bed contigs.oldchr.bed --out-prefix JBAT
ls -l JBAT.*.bed
