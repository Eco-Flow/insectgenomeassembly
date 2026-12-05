#!/bin/bash -l
# Step 7. After curation: apply the curated layout, drop mitochondrial contigs, name chromosomes by size (and their
# unlocalized pieces), rebuild the contact map, and rerun the QC on the final assembly next to the old one.
# (The B. juncea kit also adds sequence from hap2 here. The L. flavolineata HiFi reads come from several wasps, step 3b,
# so there is no second haplotype; same script as the P. dominula kit's.)
# Results: final_vs_old.tsv (QC), old_vs_new.summary.tsv (N50s, chromosomes, telomeres, BUSCO location),
#   old_vs_new.chromosomes.tsv, old_vs_new.old_to_new.tsv (where each old chromosome's sequence went).
# Before submitting: copy 06e_curated/curated.assembly (or your Juicebox export of it after review, Assembly > Export
#   Assembly) to 05_yahs/out_JBAT.review.assembly. Chromosomes are named from 06e_curated/curated.layout.tsv; without
#   it, every scaffold of at least MIN_CHROM is called a chromosome.
#$ -N lf07_final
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
require yahs minimap2 samtools seqkit busco merqury juicertools "$Y/out_JBAT.liftover.agp:step 5" "$Y/yahs.bin:step 5" \
  "$C:step 4" "$C.fai:step 4" "$BASE/01_kmers/reads.meryl:step 1" "$BASE/06_tracks/contigs_vs_old.paf:step 6" \
  "$BASE/06_tracks/contigs.telomeres.txt:step 6" "$BASE/03_qc/old_assembly.fa:step 0" "$BUSCO_LINEAGE:step 0" "$MITO:part of the kit, in reference/; copy the kit to Myriad again"
run yahs juicer post -o curated "$Y/out_JBAT.review.assembly" "$Y/out_JBAT.liftover.agp" "$C"

# mitochondrial contigs out; chromosomes named chr01.. by size; the rest unplaced_001..
run minimap2 minimap2 -x asm20 -t "$THREADS" "$MITO" curated.FINAL.fa 2>/dev/null \
  | awk '{span[$1]+=$4-$3; len[$1]=$2} END{for(c in span) if(span[c]/len[c]>0.5) print c}' > mito_scaffolds.txt
python3 "$BASE/scripts/helpers/rename_by_size.py" curated.FINAL.fa curated.FINAL.agp \
    --exclude mito_scaffolds.txt --min-chrom "$MIN_CHROM" $([ -s "$LAYOUT" ] && echo --layout "$LAYOUT") \
    --out Lflavolineata_v2   # Lflavolineata_v2.fa, .agp, .names.tsv
run samtools samtools faidx Lflavolineata_v2.fa

# contact map of the final assembly
run yahs juicer pre "$Y/yahs.bin" Lflavolineata_v2.agp "$C.fai" 2> juicer_pre.log \
  | sort -k2,2d -k6,6d -T "$F" --parallel=8 -S 32G | awk 'NF' > alignments_sorted.txt
cut -f1,2 Lflavolineata_v2.fa.fai > Lflavolineata_v2.chrom.sizes
run juicertools juicer_tools pre alignments_sorted.txt Lflavolineata_v2.hic Lflavolineata_v2.chrom.sizes \
  || echo "WARNING: juicer_tools pre failed (see above); the QC below still runs"
rm -f alignments_sorted.txt

# QC: new vs old
Q=$F/qc; mkdir -p "$Q"; cd "$Q"
rm -rf busco/new   # the final FASTA changes with each run; the old assembly's BUSCO is reused
for pair in "new:$F/Lflavolineata_v2.fa" "old:$BASE/03_qc/old_assembly.fa"; do
  name=${pair%%:*}; fa=${pair#*:}
  run seqkit seqkit stats -a -T "$fa" > "$name.seqkit.tsv"
  python3 "$BASE/scripts/helpers/contig_telomeres.py" "$fa" "$TELO_G" --bed "$name.telomeres.bed" > "$name.telomeres.txt"
  if [ "$name" = old ] && [ -d "$BASE/03_qc/busco/old" ]; then mkdir -p busco && cp -r "$BASE/03_qc/busco/old" busco/; fi
  [ -s "busco/$name/short_summary.specific.hymenoptera_odb10.$name.txt" ] || \
    run busco busco -i "$fa" -m genome -l "$BUSCO_LINEAGE" --offline -c "$THREADS" -o "$name" --out_path busco -f > "busco_$name.log" 2>&1
done
MQ=$($CT exec "$SIF/merqury.sif" bash -c 'dirname $(readlink -f $(which merqury.sh))')
export SINGULARITYENV_MERQURY=$MQ APPTAINERENV_MERQURY=$MQ
# fresh each run: Merqury reuses an existing Lflavolineata_v2.meryl (stale if the FASTA changed) and appends to its tables
rm -rf merqury/new; mkdir -p merqury/new && ( cd merqury/new && run merqury merqury.sh "$BASE/01_kmers/reads.meryl" "$F/Lflavolineata_v2.fa" new )
{ mq_row new "$F/Lflavolineata_v2.fa" merqury/new new
  awk -F'\t' '$1=="old"' "$BASE/03_qc/merqury_summary.tsv" 2>/dev/null || true; } > merqury_summary.tsv
python3 "$BASE/scripts/helpers/qc_table.py" "$Q" | grep -v "satellite_fraction_reads" | tee "$F/final_vs_old.tsv"

# old vs new side by side (N50s, chromosomes, telomeres, where the BUSCO genes sit) and where each old chromosome went.
# The old tracks are in reference/old_assembly_tracks (contig_telomeres.py and N runs on the old FASTA). The old
# assembly has no satellite track, so its satellite rows read 0; the new one uses SAT_RANGES (config.sh), if set. Old chromosome 1 holds the mitogenome (25.77-25.85 Mb, between two gaps).
OT=$BASE/reference/old_assembly_tracks
[ -s "$BASE/03_qc/old_assembly.fa.fai" ] || run samtools samtools faidx "$BASE/03_qc/old_assembly.fa"
bo=$(ls busco/old/run_*/full_table.tsv 2>/dev/null | head -1 || true); bn=$(ls busco/new/run_*/full_table.tsv 2>/dev/null | head -1 || true)
python3 "$BASE/scripts/helpers/assembly_compare.py" \
  "name=old,layout=$BASE/03_qc/old_assembly.fa.fai,telomeres=$OT/old.telomeres.bed,gaps=$OT/old.gaps.bed${bo:+,busco=$Q/$bo}" \
  "name=new,layout=$F/Lflavolineata_v2.agp,telomeres=$BASE/06_tracks/contigs.telomeres.bed${bn:+,busco=$Q/$bn}${SAT_RANGES:+,satellite=$BASE/06_tracks/contigs.satellite.bed}" \
  --old-paf "$BASE/06_tracks/contigs_vs_old.paf" --out "$F/old_vs_new" ${SAT_NAME:+--sat-label "${SAT_NAME#sat}-bp satellite"}
