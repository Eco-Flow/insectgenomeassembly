#!/bin/bash -l
# Step 5. Scaffold with YaHS (no -e, as in the Omni-C kits, so every species is scaffolded the same way), then build the .hic files for viewing
# the result and for manual curation in Juicebox Assembly Tools (JBAT).
#$ -N vc05_yahs
#$ -pe smp 8
#$ -l mem=8G
#$ -l h_rt=12:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
cd "$BASE/05_yahs"
C=$BASE/04_omnic/contigs.fa
require yahs samtools seqkit juicertools "$C:step 4" "$C.fai:step 4" "$BASE/04_omnic/omnic_namesorted.bam:step 4"
export SINGULARITYENV__JAVA_OPTIONS="-Xmx56g" APPTAINERENV__JAVA_OPTIONS="-Xmx56g"
# --no-contig-ec: YaHS may not break contigs here. Breaks come only from step 6b, which tests the breaks of a YaHS run
# with contig correction on (step 5b, q40) against the Hi-C contact curve and applies those that pass; step 6e cannot
# lay out contigs that YaHS has already cut elsewhere. As run for B. juncea (its step 5b: the breaks follow Hi-C
# coverage dips at satellite arrays). Other settings: qsub -v YAHS_OPTS="..." (compare them with step 5b).
YAHS_OPTS=${YAHS_OPTS:---no-contig-ec}

run yahs yahs $YAHS_OPTS -o yahs "$C" "$BASE/04_omnic/omnic_namesorted.bam" > yahs.log 2>&1
run samtools samtools faidx yahs_scaffolds_final.fa
run seqkit seqkit stats -a -T yahs_scaffolds_final.fa > yahs_scaffolds_final.seqkit.tsv

# Contact map of the YaHS scaffolds (to look at before curating)
run yahs juicer pre yahs.bin yahs_scaffolds_final.agp "$C.fai" 2> juicer_pre.log \
  | sort -k2,2d -k6,6d -T "$BASE/05_yahs" --parallel=8 -S 32G | awk 'NF' > alignments_sorted.txt
cut -f1,2 yahs_scaffolds_final.fa.fai > yahs_scaffolds_final.chrom.sizes
run juicertools juicer_tools pre alignments_sorted.txt yahs_scaffolds.hic yahs_scaffolds_final.chrom.sizes
rm -f alignments_sorted.txt

# Files for manual curation in Juicebox Assembly Tools: out_JBAT.hic + out_JBAT.assembly
run yahs juicer pre -a -o out_JBAT yahs.bin yahs_scaffolds_final.agp "$C.fai" > out_JBAT.log 2>&1
grep PRE_C_SIZE out_JBAT.log | awk '{print $2" "$3}' > out_JBAT.chrom.sizes
run juicertools juicer_tools pre -n out_JBAT.txt out_JBAT.hic out_JBAT.chrom.sizes   # -n: see 06f
rm -f out_JBAT.txt
ls -lh out_JBAT.hic out_JBAT.assembly yahs_scaffolds.hic
