#!/bin/bash -l
# Step 6b. Evidence for curation from the Omni-C contacts alone, so that no join or cut rests on judgement by eye:
#   1. test YaHS's contig breaks (from its contig-correction run, step 5b) and joins against the genome's own
#      contact-vs-distance curve; keep only the cuts where contact across falls to the between-chromosome background
#   2. group the contigs (cut where verified) into chromosomes; the number of groups is a data-driven chromosome count
#   3. test every mutual-best end link from the grouping the same way. This separates real joins, including fusions with
#      internal telomere arrays, from telomere ends that only meet in the nucleus.
# Rules added 10 Nov 2026 (P. dominula kit's README, "Layout rules"; B. juncea took them on 12 Nov 2026, the 28 Oct
# version of this step is in scripts_2026-10-28/): a YaHS break is cut only if contact across also fails at 1-3 Mb (a dip
# within 1 Mb alone is satellite or another unmappable stretch: 'far only'); and a telomere array >= 2 kb facing a contig
# end within 100 kb of it marks the chromosome end, the sequence beyond it cut off (1b; helpers/telomere_tails.py).
# The cuts used from here on, both kinds, are in cuts.tsv. Since 11 Nov 2026 the joins in 3 are tested on the piece at each
# joined end, as the layout will hold it (junction_test.py --cuts), not on the whole contig: a join at a cut contig had its
# 1-3 Mb ratio measured partly beyond the cut, in another chromosome.
# 14 Nov 2026: the between-chromosome controls come from the raw data alone (end pairs of different contigs, less
# pairs whose contact holds at 1-3 Mb); before, they were picked with the old assembly. Breaks inside satellite are
# not tested; a cut at an internal telomere array goes to the array's outer edge. The old assembly (--oldchr) only
# labels rows and tracks; no step 6b decision uses it.
# Optional: 06b_grouping/extra_junctions.tsv with lines "join contigA L|R contigB L|R" or "cut contig position".
# Adds a Juicebox track, 06_tracks/JBAT.grouping.groups.bed (group of each contig or piece; * = assigned after grouping).
#$ -N bj06b_group
#$ -pe smp 1
#$ -l mem=8G
#$ -l h_rt=6:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
G=$BASE/06b_grouping; S=$BASE/06_tracks; H=$BASE/scripts/helpers; mkdir -p "$G"; cd "$G"
PAIRS=$BASE/04_omnic/mapped.pairs.gz; GEN=$BASE/04_omnic/contigs.genome; AGP=$BASE/05_yahs/yahs_scaffolds_final.agp
EC=$BASE/05b_yahs_settings/q40/yahs_scaffolds_final.agp       # YaHS with contig correction on: its breaks are the candidate cuts
TRACKS="--telomeres $S/contigs.telomeres.bed --oldchr $S/contigs.oldchr.bed"
# 14 Nov 2026: YaHS breaks inside satellite arrays are not tested (no unique pairs there); see junction_test.py
[ -s "$S/contigs.satellite.bed" ] && TRACKS="$TRACKS --satellite $S/contigs.satellite.bed"
EXTRA=""; [ -s extra_junctions.tsv ] && EXTRA="--extra extra_junctions.tsv"
require "$PAIRS:step 4" "$GEN:step 4" "$AGP:step 5" "$S/contigs.telomeres.txt:step 6" "$S/contigs.oldchr.bed:step 6"
# the step 5 scaffolds must hold whole contigs: the only breaks are the ones tested here (see step 5)
nb=$(awk -F'\t' 'NR==FNR {len[$1]=$2; next} !/^#/ && $5=="W" && ($7!=1 || $8!=len[$6]) {n++} END {print n+0}' "$GEN" "$AGP")
if [ "$nb" -gt 0 ]; then
  echo "Step 5 broke $nb contig pieces itself (YaHS contig correction on). Run step 5 again with --no-contig-ec (the"
  echo "default since 10 Nov 2026), then step 6 and this step. Stopped before doing anything."; exit 1
fi

echo "== 1. YaHS breaks and joins"
if [ -s "$EC" ]; then
  python3 "$H/junction_test.py" "$PAIRS" "$GEN" $TRACKS --agp-ec "$EC" --agp "$AGP" --prefix junctions_yahs
else
  echo "no contig-correction AGP ($EC): no cuts tested"; : > junctions_yahs.cuts.tsv
fi
echo "== 1b. telomere arrays a little way in from contig ends"
python3 "$H/telomere_tails.py" "$S/contigs.telomeres.bed" "$GEN" --cuts junctions_yahs.cuts.tsv > telomere_tails.cuts.tsv
cat junctions_yahs.cuts.tsv telomere_tails.cuts.tsv > cuts.tsv
echo "== 2. grouping (verified cuts and telomere tails applied)"
python3 "$H/hic_grouping.py" "$PAIRS" "$GEN" --agp "$AGP" --telomeres "$S/contigs.telomeres.bed" \
    --satellite "$S/contigs.satellite.bed" --oldchr "$S/contigs.oldchr.bed" --cuts cuts.tsv --prefix grouping
echo "== 3. mutual-best end links and YaHS joins"
python3 "$H/junction_test.py" "$PAIRS" "$GEN" $TRACKS --agp "$AGP" --end-links grouping.end_links.tsv $EXTRA --cuts cuts.tsv \
    --prefix junctions
cd "$S"
python3 "$H/jbat_tracks.py" "$BASE/05_yahs/out_JBAT.assembly" "$G/grouping.groups.bed" --out-prefix JBAT
