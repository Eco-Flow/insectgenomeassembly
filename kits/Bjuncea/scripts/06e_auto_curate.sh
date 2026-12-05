#!/bin/bash -l
# Step 6e. The curated layout, built by rule from the step 6b/6d evidence (auto_curate.py; the rules are in the README
# under "Curation"), with Juicebox tracks for it. Then a check of the unplaced contigs: are they copies of sequence already
# in the chromosomes (duplicated chromosome ends, haplotigs left in hap1), or sequence the chromosomes lack?
# Chain rule (11 Nov 2026; helpers/chain_links.py; the P. dominula kit's README, "Layout rules added 11 Nov 2026"): the layout is built twice.
# Pass 1 (pass1.*) uses the 6b joins alone. chain_links.py then reads the Hi-C pairs again and joins the free (uncapped)
# ends of pass 1's chains within each group: each end the other's best partner, and the junction test passed at the chain
# level (chain_links.tsv: every pair tested; chain_links.joins.tsv: the joins). Pass 2 (curated.*) adds those joins.
# Revised 11 Nov 2026 after the first L. flavolineata run: chain_links.py takes every pass-1 chain as a unit (each arm
# of a two-arm chromosome too), merges chains as it joins them and scores the merged chain, skips chains < 50 kb,
# refuses 'far excess'; a telomere cap needs an array >= 2 kb (both helpers). P. dominula README: "Chain rule, second version".
# B. juncea took these rules on 12 Nov 2026 (README: "Layout with the rules of 10-11 November 2026"); the 28 Oct version
# of this step is in scripts_2026-10-28/.
#$ -N bj06e_curate
#$ -pe smp 4
#$ -l mem=8G
#$ -l h_rt=8:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
E=$BASE/06e_curated; G=$BASE/06b_grouping; S=$BASE/06_tracks; Y=$BASE/05_yahs; H=$BASE/scripts/helpers
C=$BASE/04_omnic/contigs.fa; GEN=$BASE/04_omnic/contigs.genome
mkdir -p "$E"; cd "$E"
require samtools minimap2 "$C:step 4" "$GEN:step 4" "$BASE/04_omnic/mapped.pairs.gz:step 4" "$Y/out_JBAT.assembly:step 5" "$Y/out_JBAT.liftover.agp:step 5" \
  "$S/contigs.telomeres.txt:step 6" "$G/grouping.groups.bed:step 6b" "$G/junctions.tsv:step 6b"
[ -e "$G/cuts.tsv" ] || { echo "Missing $G/cuts.tsv: run step 6b again (it writes the cut list since 10 Nov 2026)"; exit 1; }
GROUPS_BED=$G/grouping.groups.bed   # replaced by arm_pairs.groups.bed when arm pairs are merged (pass 3)
curate() {  # the same rules each pass; extra options last
  python3 "$H/auto_curate.py" "$GROUPS_BED" "$G/junctions.tsv" "$G/cuts.tsv" "$GEN" \
      "$S/contigs.telomeres.bed" "$Y/out_JBAT.assembly" --liftover "$Y/out_JBAT.liftover.agp" --satellite "$S/contigs.satellite.bed" \
      --end-links "$G/grouping.end_links.tsv" "$@"
}
echo "== pass 1: the 6b joins"
curate --prefix pass1
echo "== chain rule: free chain ends of one group, mutual best and tested"
python3 "$H/chain_links.py" "$BASE/04_omnic/mapped.pairs.gz" "$GEN" pass1.agp pass1.layout.tsv "$S/contigs.telomeres.bed" \
    --prefix chain_links
echo "== pass 2: with the chain joins"
curate --chain-joins chain_links.joins.tsv --prefix curated
echo "== arm pairs: one-telomere lines in different groups that contact like one chromosome (helpers/arm_pairs.py)"
rm -f arm_pairs.groups.bed arm_pairs.unloc.tsv
python3 "$H/arm_pairs.py" "$BASE/04_omnic/mapped.pairs.gz" curated.agp curated.layout.tsv "$G/grouping.groups.bed" --prefix arm_pairs
if [ -s arm_pairs.groups.bed ] || [ -s arm_pairs.unloc.tsv ]; then
  # arm pairs in one group (two one-capped chains are joined at their uncapped ends); a line capped at both ends that
  # Hi-C puts in another chromosome goes in as its unlocalized piece (--unloc-into)
  echo "== pass 3: pass 2 again with the arm-pair decisions"
  if [ -s arm_pairs.groups.bed ]; then GROUPS_BED=$E/arm_pairs.groups.bed; fi
  UNLOC=""; if [ -s arm_pairs.unloc.tsv ]; then UNLOC="--unloc-into arm_pairs.unloc.tsv"; fi
  curate --chain-joins chain_links.joins.tsv $UNLOC --prefix curated
fi
python3 "$H/jbat_tracks.py" curated.assembly "$S/contigs.telomeres.bed" "$S/contigs.satellite.bed" "$GROUPS_BED" \
    "$S/contigs.oldchr.bed" --liftover "$Y/out_JBAT.liftover.agp" --out-prefix JBAT

# unplaced contigs against the placed ones (named as samtools names regions: contig, or contig:start-end for cut pieces)
awk -F'\t' 'NR==FNR{len[$1]=$2; next} !/^#/ && $5=="W"{r=($7==1 && $8==len[$6]) ? $6 : $6":"$7"-"$8
    print r > ($1 ~ /^unplaced/ ? "unplaced.regions" : "placed.regions")}' "$GEN" curated.agp
run samtools samtools faidx "$C" -r placed.regions > placed.fa
run samtools samtools faidx "$C" -r unplaced.regions > unplaced.fa
run minimap2 minimap2 -x asm20 -t "$THREADS" placed.fa unplaced.fa > unplaced_vs_placed.paf
python3 "$H/unplaced_copies.py" unplaced_vs_placed.paf unplaced.regions "$GEN" \
    --satellite "$S/contigs.satellite.bed" --telomeres "$S/contigs.telomeres.bed" > unplaced_copies.tsv
rm -f placed.fa unplaced.fa
