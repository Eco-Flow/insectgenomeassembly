#!/bin/bash -l
# Step 6g. The small files behind the summary page, in one bundle to copy off Myriad: the curated layout and its decision
# log, the step 6 tracks, the 6b-6d tests, the QC tables, the end of each step's last log, and the curated contact map as
# a 250-kb matrix (juicer_tools dump) for plotting; after step 7, also the final assembly's tables. Nothing is changed.
# Output: report_bundle.tar.gz (a few MB).
#$ -N lf06g_report
#$ -pe smp 2
#$ -l mem=8G
#$ -l h_rt=1:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
E=$BASE/06e_curated
require juicertools "$E/curated_JBAT.hic:step 6f" "$E/curated.agp:step 6e"
R=$BASE/report_bundle; rm -rf "$R"; mkdir -p "$R/logs"
export SINGULARITYENV__JAVA_OPTIONS="-Xmx12g" APPTAINERENV__JAVA_OPTIONS="-Xmx12g"
run juicertools juicer_tools dump observed NONE "$E/curated_JBAT.hic" assembly assembly BP 250000 "$R/curated_JBAT.250kb.txt"
gzip -f "$R/curated_JBAT.250kb.txt"

cd "$BASE"
for f in 01_kmers/genome_size.txt 01_kmers/telomere_reads/telo_reads_anchor.tsv 02_hifiasm/genome_size.txt \
         02b_purged/hifiasm_primary/cutoffs 02b_purged/hifiasm_primary/dups.overruled.txt \
         02b_purged/hifiasm_primary_kmercut/cutoffs 02b_purged/hifiasm_primary_kmercut/dups.overruled.txt \
         03b_haplotypes/allele_fractions.txt 03b_haplotypes/regions.txt 03_qc/qc_summary.tsv 03_qc/merqury_summary.tsv 04_omnic/contigs.genome 04_omnic/dedup.stats.txt \
         05_yahs/yahs_scaffolds_final.agp 05_yahs/yahs_scaffolds_final.seqkit.tsv \
         06_tracks/contigs.telomeres.bed 06_tracks/contigs.telomeres.txt 06_tracks/contigs.satellite.bed \
         06_tracks/contigs.trf_periods.tsv 06_tracks/contigs.oldchr.bed 06_tracks/old_vs_new.old_chromosomes.tsv \
         06_tracks/old_vs_new.contigs_spanning.tsv 06_tracks/old_vs_new.yahs_scaffolds.tsv \
         06b_grouping/grouping.groups.bed 06b_grouping/grouping.groups.tsv 06b_grouping/grouping.contigs.tsv \
         06b_grouping/grouping.end_links.tsv 06b_grouping/junctions.tsv 06b_grouping/junctions_yahs.tsv 06b_grouping/cuts.tsv \
         06c_fusions/telomere_pairs.tsv 06d_heatmaps/pair_heatmaps.png 06d_heatmaps/pair_heatmaps.corners.tsv \
         06e_curated/curated.agp 06e_curated/curated.layout.tsv 06e_curated/curated.log.tsv 06e_curated/curated.assembly \
         06e_curated/pass1.layout.tsv 06e_curated/chain_links.tsv 06e_curated/chain_links.joins.tsv \
         06e_curated/unplaced_copies.tsv 06e_curated/arm_pairs.tsv 06e_curated/curated_JBAT.assembly 06e_curated/curated_JBAT.chrom.sizes \
         05_yahs/out_JBAT.review.assembly 07_final/final_vs_old.tsv 07_final/old_vs_new.* 07_final/Lflavolineata_v2.agp \
         07_final/Lflavolineata_v2.names.tsv 07_final/mito_scaffolds.txt 07_final/qc/merqury_summary.tsv 03_qc/merqury/old/*.spectra-cn.fl.png 07_final/qc/merqury/new/*.spectra-cn.fl.png \
         08_liftoff/unmapped_features.txt 08_liftoff/missing_blocks.tsv 08_liftoff/missing_blocks.alignments.tsv; do
  if [ -e "$f" ]; then mkdir -p "$R/$(dirname "$f")"; cp "$f" "$R/$f"; else echo "not found (skipped): $f"; fi
done
# Step 8: one line per lifted gene and transcript (sequence, start, end, strand, Liftoff's attributes: coverage,
# sequence_ID, extra copies, valid ORF), so each DEG can be placed on a chromosome, an unlocalized piece or an unplaced one
g=08_liftoff/Lflavolineata_v2.liftoff.gff3; [ -s "${g}_polished" ] && g=${g}_polished
if [ -s "$g" ]; then
  mkdir -p "$R/08_liftoff"
  awk -F'\t' -v OFS='\t' '$3=="gene" || $3=="mRNA" || $3=="transcript" {print $1, $3, $4, $5, $7, $9}' "$g" | gzip > "$R/08_liftoff/lifted_genes.tsv.gz"
else echo "not found (skipped): $g"; fi
for s in lf00_setup lf01_kmers lf01b_telreads lf02_hifiasm lf02b_purge lf02c_flye lf03_qc lf03b_haps lf04_omnic lf05_yahs \
         lf05b_yahs_set lf06_tracks lf06b_group lf06c_fusion lf06d_heatmaps lf06e_curate lf06f_map lf07_final lf08_liftoff \
         lf08b_missing; do
  f=$(ls -t logs/$s.o* 2>/dev/null | head -1 || true)
  [ -n "$f" ] && grep -v "^INFO:" "$f" | tail -n 400 > "$R/logs/$s.log" || true
done
tar czf report_bundle.tar.gz report_bundle
ls -lh report_bundle.tar.gz
