#!/bin/bash -l
# Step 8. Carry the V2 gene annotation (the one used for the RNA-seq, GO, CAFE and synteny) onto the new assembly.
# Gene IDs are kept, so the DEG and GO tables can be matched directly. Check how many genes transfer: genes that
# fail to transfer are mostly expected to be the TE-derived models (or sit in sequence that was duplicated).
#$ -N lf08_liftoff
#$ -pe smp 8
#$ -l mem=4G
#$ -l h_rt=12:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
mkdir -p "$BASE/08_liftoff" && cd "$BASE/08_liftoff"
require liftoff "$BASE/07_final/Lflavolineata_v2.fa:step 7" "$BASE/03_qc/old_assembly.fa:step 0" "$OLD_GFF:step 0"

# Liftoff reuses the alignments in its -dir and the minimap2 index it saves next to the target FASTA (Lflavolineata_v2.fa.mmi,
# built only if missing). Both are stale after a new step 7
rm -rf liftoff_tmp "$BASE/07_final/Lflavolineata_v2.fa.mmi"
run liftoff liftoff "$BASE/07_final/Lflavolineata_v2.fa" "$BASE/03_qc/old_assembly.fa" -g "$OLD_GFF" \
    -o Lflavolineata_v2.liftoff.gff3 -u unmapped_features.txt -p "$THREADS" -copies -polish -dir liftoff_tmp

gff=Lflavolineata_v2.liftoff.gff3; [ -s "${gff}_polished" ] && gff=${gff}_polished   # -polish writes a polished copy alongside
# -copies adds extra copies (extra_copy_number >= 1); count them apart from the genes themselves
old=$(awk '$3=="gene"' "$OLD_GFF" | wc -l)
new=$(awk '$3=="gene" && $9 !~ /extra_copy_number=[1-9]/' "$gff" | wc -l)
copies=$(awk '$3=="gene" && $9 ~ /extra_copy_number=[1-9]/' "$gff" | wc -l)
echo "genes in V2: $old; lifted to the new assembly: $new, plus $copies extra copies ($gff); unmapped features: $(wc -l < unmapped_features.txt)"
