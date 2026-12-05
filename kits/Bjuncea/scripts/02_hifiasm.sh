#!/bin/bash -l
# Step 2. Contig assembly with hifiasm 0.25.0 (the old assembly used hifiasm 0.15.4 + purge_dups, 2021).
#   a) Hi-C-phased: Omni-C reads split the two haplotypes -> hap1 and hap2, each a full haploid assembly.
#      This avoids keeping both haplotypes of the satellite-rich regions in one assembly (the 2x satellite problem).
#   b) HiFi-only primary assembly, for comparison. It reuses the corrected reads and overlaps saved by (a).
# --telo-m keeps telomere-capped contig ends.
#$ -N bj02_hifiasm
#$ -pe smp 12
#$ -l mem=8G
#$ -l h_rt=48:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
cd "$BASE/02_hifiasm"
require hifiasm samtools "$HIFI:step 0" "$HIC1:step 0" "$HIC2:step 0"

# a) Hi-C phased
[ -s "$PREFIX.hic.hap1.p_ctg.gfa" ] || \
  run hifiasm hifiasm -o "$PREFIX" -t "$THREADS" --telo-m "$TELO_C" --h1 "$HIC1" --h2 "$HIC2" "$HIFI" 2> hifiasm_hic.log

# b) HiFi-only (reuses $PREFIX.ec.bin and $PREFIX.ovlp.*.bin)
[ -s "$PREFIX.bp.p_ctg.gfa" ] || \
  run hifiasm hifiasm -o "$PREFIX" -t "$THREADS" --telo-m "$TELO_C" "$HIFI" 2> hifiasm_bp.log

for g in "$PREFIX.hic.hap1.p_ctg" "$PREFIX.hic.hap2.p_ctg" "$PREFIX.hic.p_ctg" "$PREFIX.bp.p_ctg"; do
  awk '/^S/{print ">"$2; print $3}' "$g.gfa" > "$g.fa"
  run samtools samtools faidx "$g.fa"
done

# Check hifiasm's coverage estimate. It should match the homozygous peak in 01_kmers/genome_size.txt.
# If it doesn't (a large satellite can confuse it), rerun with --hom-cov <peak>.
grep -i -E "homozygous|peak_hom|peak_het" hifiasm_hic.log | head -5 || true
