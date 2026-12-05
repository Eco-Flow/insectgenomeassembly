#!/bin/bash -l
# Step 6. Annotation tracks for curation, in Juicebox "assembly" coordinates (the out_JBAT.hic map): telomere arrays (with
# the direction they point), contig names/boundaries, and where each contig sat in the old assembly (old chromosome; a
# guide only - the Hi-C map decides, and the old map has known errors: Reassembly_2026-10/other_species_telomeres).
# Satellite: B. juncea's 296-bp satellite rule (grouping skips contigs >= 50% satellite; satellite stays unplaced) with
# this species' own satellite. contigs.trf_periods.tsv lists the tandem-repeat periods by total length in arrays >= 2 kb
# (TRF reports some regions at several periods, so totals overlap). If one period dominates, it is set in config.sh
# (SAT_RANGES: that period and 2-4x it, each +-3%) and this step is run again before 6b; otherwise the track is empty.
# Load them in Juicebox (File > Load Map: out_JBAT.hic; Assembly > Import Map Assembly: out_JBAT.assembly;
# then Show Annotation Panel > 1D annotations > Add Local: the .bed files).
#$ -N vc06_tracks
#$ -pe smp 8
#$ -l mem=4G
#$ -l h_rt=48:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
cd "$BASE/06_tracks"
C=$BASE/04_omnic/contigs.fa
require trf minimap2 samtools "$C:step 4" "$BASE/03_qc/old_assembly.fa:step 0" "$BASE/05_yahs/yahs_scaffolds_final.agp:step 5" \
  "$BASE/05_yahs/out_JBAT.assembly:step 5"

python3 "$BASE/scripts/helpers/contig_telomeres.py" "$C" "$TELO_G" --bed contigs.telomeres.bed > contigs.telomeres.txt
# TRF (single-threaded), run on THREADS parts of similar size at once. Written under another name first, so a run cut
# short is never taken as done (15 Nov 2026: V. crabro's first try was stopped at the 12-h limit inside TRF, leaving a
# partial contigs.trf.txt that a rerun would have reused)
if [ ! -s contigs.trf.txt ]; then
  rm -rf trf_parts; mkdir trf_parts
  sort -k2,2nr "$C.fai" | awk -v n="$THREADS" '{b = 0; for (i = 1; i < n; i++) if (s[i] < s[b]) b = i
      s[b] += $2; print $1 > ("trf_parts/part" b ".names")}'
  pids=""
  for f in trf_parts/part*.names; do
    p=${f%.names}
    ( run samtools samtools faidx "$C" -r "$f" > "$p.fa" && run trf trf "$p.fa" 2 7 7 80 10 50 2000 -l 10 -h -ngs > "$p.trf.txt" ) &
    pids="$pids $!"
  done
  for p in $pids; do wait "$p" || { echo "TRF failed on one part (see above)"; exit 1; }; done
  cat trf_parts/part*.trf.txt > contigs.trf.txt.part && mv contigs.trf.txt.part contigs.trf.txt && rm -rf trf_parts
  echo "TRF done on $(ls "$C.fai" >/dev/null && wc -l < "$C.fai") contigs in $THREADS parts"
fi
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
