#!/bin/bash -l
# Step 7. After curation: apply the curated layout, drop mitochondrial contigs, name chromosomes by size (and their
# unlocalized pieces), add back sequence hap1 lacks from hap2 (rescue.log.tsv), rebuild the contact map, and rerun the QC
# on the final assembly next to the old one.
# Results: final_vs_old.tsv (QC), old_vs_new.summary.tsv (N50s, chromosomes, telomeres, satellite, BUSCO location),
#   old_vs_new.chromosomes.tsv, old_vs_new.old_to_new.tsv (where each old chromosome's sequence went).
# Before submitting: copy 06e_curated/curated.assembly (or your Juicebox export of it after review, Assembly > Export
#   Assembly) to 05_yahs/out_JBAT.review.assembly. Chromosomes are named from 06e_curated/curated.layout.tsv; without
#   it, every scaffold of at least MIN_CHROM is called a chromosome.
#$ -N bj07_final
#$ -pe smp 8
#$ -l mem=10G
#$ -l h_rt=24:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
MIN_CHROM=${MIN_CHROM:-1000000}
LAYOUT=${LAYOUT:-$BASE/06e_curated/curated.layout.tsv}
F=$BASE/07_final; Y=$BASE/05_yahs; C=$BASE/04_omnic/contigs.fa
mkdir -p "$F"; cd "$F"
export SINGULARITYENV__JAVA_OPTIONS="-Xmx56g" APPTAINERENV__JAVA_OPTIONS="-Xmx56g"

[ -s "$Y/out_JBAT.review.assembly" ] || { echo "Missing $Y/out_JBAT.review.assembly (export it from Juicebox)"; exit 1; }
require yahs minimap2 meryl samtools seqkit busco merqury juicertools "$Y/out_JBAT.liftover.agp:step 5" "$Y/yahs.bin:step 5" \
  "$C:step 4" "$C.fai:step 4" "$BASE/02_hifiasm/$PREFIX.hic.hap2.p_ctg.fa:step 2" "$BASE/01_kmers/reads.meryl:step 1" \
  "$BASE/01_kmers/reads.hist:step 1" "$BASE/06_tracks/contigs_vs_old.paf:step 6" "$BASE/06_tracks/contigs.telomeres.txt:step 6" \
  "$BASE/03_qc/old_assembly.fa:step 0" "$BUSCO_LINEAGE:step 0" "$MITO:part of the kit, in reference/; copy the kit to Myriad again" "$SAT:part of the kit, in reference/; copy the kit to Myriad again"
run yahs juicer post -o curated "$Y/out_JBAT.review.assembly" "$Y/out_JBAT.liftover.agp" "$C"

# mitochondrial contigs out; chromosomes named chr01.. by size; the rest unplaced_001..
run minimap2 minimap2 -x asm20 -t "$THREADS" "$MITO" curated.FINAL.fa 2>/dev/null \
  | awk '{span[$1]+=$4-$3; len[$1]=$2} END{for(c in span) if(span[c]/len[c]>0.5) print c}' > mito_scaffolds.txt
python3 "$BASE/scripts/helpers/rename_by_size.py" curated.FINAL.fa curated.FINAL.agp \
    --exclude mito_scaffolds.txt --min-chrom "$MIN_CHROM" $([ -s "$LAYOUT" ] && echo --layout "$LAYOUT") \
    --out hap1_named   # hap1_named.fa, .agp, .names.tsv

# Sequence that hap1 lacks but hap2 has, and that the reads put on both chromosome copies (helpers/hap2_rescue.py). It
# fills gaps in the chromosomes, or becomes new unlocalized or unplaced pieces. Every candidate and decision: rescue.log.tsv
H2=$BASE/02_hifiasm/$PREFIX.hic.hap2.p_ctg.fa
run minimap2 minimap2 -x asm5 -t "$THREADS" --secondary=no hap1_named.fa "$H2" 2>/dev/null > hap2_vs_hap1.paf
python3 "$BASE/scripts/helpers/hap2_rescue.py" find --paf hap2_vs_hap1.paf --hap2 "$H2" --agp hap1_named.agp --out rescue
rm -rf rescue.meryl rescue_reads.meryl; : > rescue_reads.txt
if [ -s rescue.candidates.fa ]; then   # read count of each candidate 21-mer (the first input of intersect gives the count)
  run meryl meryl count k=21 threads="$THREADS" rescue.candidates.fa output rescue.meryl
  run meryl meryl intersect output rescue_reads.meryl "$BASE/01_kmers/reads.meryl" rescue.meryl
  run meryl meryl print rescue_reads.meryl > rescue_reads.txt
fi
python3 "$BASE/scripts/helpers/hap2_rescue.py" apply --asm hap1_named.fa --agp hap1_named.agp --names hap1_named.names.tsv \
    --hap2 "$H2" --candidates rescue.candidates.tsv --kmers rescue_reads.txt --hist "$BASE/01_kmers/reads.hist" \
    --satellite "$SAT" --out Bjuncea_v2   # Bjuncea_v2.fa, .agp, .names.tsv
rm -rf rescue.meryl rescue_reads.meryl rescue_reads.txt hap1_named.fa
run samtools samtools faidx Bjuncea_v2.fa

# contact map of the final assembly. The hap2 pieces have no Hi-C alignments in yahs.bin, so the map's AGP has gaps of the
# same length in their place, and leaves out pieces made only of hap2
awk -F'\t' -v OFS='\t' '!/^#/ && $5=="W" && $6 ~ /^h2tg/{$5="N"; $6=$3-$2+1; $7="scaffold"; $8="no"; $9="na"} {print}' \
    Bjuncea_v2.agp > map.agp
awk -F'\t' 'NR==FNR{if($5=="W") w[$1]; next} /^#/ || ($1 in w)' map.agp map.agp > map_hap1.agp
run yahs juicer pre "$Y/yahs.bin" map_hap1.agp "$C.fai" 2> juicer_pre.log \
  | sort -k2,2d -k6,6d -T "$F" --parallel=8 -S 32G | awk 'NF' > alignments_sorted.txt
cut -f1,2 Bjuncea_v2.fa.fai > Bjuncea_v2.chrom.sizes
run juicertools juicer_tools pre alignments_sorted.txt Bjuncea_v2.hic Bjuncea_v2.chrom.sizes \
  || echo "WARNING: juicer_tools pre failed (see above); the QC below still runs"
rm -f alignments_sorted.txt

# QC: new vs old
Q=$F/qc; mkdir -p "$Q"; cd "$Q"
rm -rf busco/new   # the final FASTA changes with each run; the old assembly's BUSCO is reused
for pair in "new:$F/Bjuncea_v2.fa" "old:$BASE/03_qc/old_assembly.fa"; do
  name=${pair%%:*}; fa=${pair#*:}
  run seqkit seqkit stats -a -T "$fa" > "$name.seqkit.tsv"
  python3 "$BASE/scripts/helpers/satellite_kmer_fraction.py" "$SAT" "$fa" > "$name.satellite.txt"
  python3 "$BASE/scripts/helpers/contig_telomeres.py" "$fa" "$TELO_G" --bed "$name.telomeres.bed" > "$name.telomeres.txt"
  if [ "$name" = old ] && [ -d "$BASE/03_qc/busco/old" ]; then mkdir -p busco && cp -r "$BASE/03_qc/busco/old" busco/; fi
  [ -s "busco/$name/short_summary.specific.hymenoptera_odb10.$name.txt" ] || \
    run busco busco -i "$fa" -m genome -l "$BUSCO_LINEAGE" --offline -c "$THREADS" -o "$name" --out_path busco -f > "busco_$name.log" 2>&1
done
MQ=$($CT exec "$SIF/merqury.sif" bash -c 'dirname $(readlink -f $(which merqury.sh))')
export SINGULARITYENV_MERQURY=$MQ APPTAINERENV_MERQURY=$MQ
# fresh each run: Merqury reuses an existing Bjuncea_v2.meryl (stale if the FASTA changed) and appends to its tables
rm -rf merqury/new; mkdir -p merqury/new && ( cd merqury/new && run merqury merqury.sh "$BASE/01_kmers/reads.meryl" "$F/Bjuncea_v2.fa" new )
{ mq_row new "$F/Bjuncea_v2.fa" merqury/new new
  awk -F'\t' '$1=="old"' "$BASE/03_qc/merqury_summary.tsv" 2>/dev/null || true; } > merqury_summary.tsv
python3 "$BASE/scripts/helpers/qc_table.py" "$Q" | tee "$F/final_vs_old.tsv"

# old vs new side by side (N50s, chromosomes, telomeres, satellite, where the BUSCO genes sit) and where each old
# chromosome went. The old tracks are in reference/old_assembly_tracks (TRF + contig_telomeres.py on the old FASTA).
OT=$BASE/reference/old_assembly_tracks
[ -s "$BASE/03_qc/old_assembly.fa.fai" ] || run samtools samtools faidx "$BASE/03_qc/old_assembly.fa"
bo=$(ls busco/old/run_*/full_table.tsv 2>/dev/null | head -1 || true); bn=$(ls busco/new/run_*/full_table.tsv 2>/dev/null | head -1 || true)
python3 "$BASE/scripts/helpers/assembly_compare.py" \
  "name=old,layout=$BASE/03_qc/old_assembly.fa.fai,telomeres=$OT/old.telomeres.bed,satellite=$OT/old.satellite.bed,gaps=$OT/old.gaps.bed${bo:+,busco=$Q/$bo}" \
  "name=new,layout=$F/Bjuncea_v2.agp,telomeres=$BASE/06_tracks/contigs.telomeres.bed,satellite=$BASE/06_tracks/contigs.satellite.bed${bn:+,busco=$Q/$bn}" \
  --old-paf "$BASE/06_tracks/contigs_vs_old.paf" --out "$F/old_vs_new"
