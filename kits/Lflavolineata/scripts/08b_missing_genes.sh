#!/bin/bash -l
# Step 8b, a check (changes nothing). Where are the V2 genes that Liftoff could not place? Unmapped genes that cluster on
# the old assembly (>= 5, each within 100 kb of the next) are cut out with 50 kb either side and aligned to the new
# assembly, to hap2 and to the hifiasm primary contigs. The read count of their 21-mers says whether each block is on both
# chromosome copies, on one only, or is a repeat the old assembly collapsed (helpers/missing_blocks.py).
# Results: 08_liftoff/missing_blocks.tsv (one row per block and assembly), missing_blocks.alignments.tsv
#$ -N lf08b_missing
#$ -pe smp 8
#$ -l mem=4G
#$ -l h_rt=2:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
mkdir -p "$BASE/08_liftoff" && cd "$BASE/08_liftoff"
H=$BASE/02_hifiasm; M=missing_blocks
require minimap2 meryl "$BASE/08_liftoff/Lflavolineata_v2.liftoff.gff3:step 8" "$BASE/07_final/Lflavolineata_v2.fa:step 7" \
  "$H/$PREFIX.hic.hap2.p_ctg.fa:step 2" "$H/$PREFIX.bp.p_ctg.fa:step 2" "$BASE/01_kmers/reads.meryl:step 1" "$BASE/01_kmers/reads.hist:step 1" \
  "$BASE/03_qc/old_assembly.fa:step 0" "$OLD_GFF:step 0"

python3 "$BASE/scripts/helpers/missing_blocks.py" bed --gff "$OLD_GFF" --unmapped unmapped_features.txt \
    --asm "$BASE/03_qc/old_assembly.fa" --out $M   # $M.bed, $M.fa
cat $M.bed
pafs=()
for pair in "new:$BASE/07_final/Lflavolineata_v2.fa" "hap2:$H/$PREFIX.hic.hap2.p_ctg.fa" "primary:$H/$PREFIX.bp.p_ctg.fa"; do
  run minimap2 minimap2 -x asm5 -t "$THREADS" "${pair#*:}" $M.fa 2>/dev/null > "$M.${pair%%:*}.paf"
  pafs+=("${pair%%:*}=$M.${pair%%:*}.paf")
done

# read count of each block 21-mer (the first input of intersect gives the count)
rm -rf $M.meryl ${M}_reads.meryl
run meryl meryl count k=21 threads="$THREADS" $M.fa output $M.meryl
run meryl meryl intersect output ${M}_reads.meryl "$BASE/01_kmers/reads.meryl" $M.meryl
run meryl meryl print ${M}_reads.meryl > ${M}_reads.txt
python3 "$BASE/scripts/helpers/missing_blocks.py" report --out $M --kmers ${M}_reads.txt --hist "$BASE/01_kmers/reads.hist" --paf "${pafs[@]}"
rm -rf $M.meryl ${M}_reads.meryl ${M}_reads.txt
