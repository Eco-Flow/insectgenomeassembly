#!/bin/bash -l
# Step 3b. How many haplotypes are in the HiFi reads? A check that the reads come from one diploid wasp, as the
# DToL record says (one female). Map the HiFi reads to the old assembly and, at each variable site of its three largest
# scaffolds, take the fraction of reads with the minor allele.
#  - one diploid wasp: one peak near 0.5;
#  - a pool of sisters: a second peak near 0.25; several wasps: no peak, a decline towards rare alleles (L. flavolineata).
# Sites are kept at read depths 0.65-1.4x the homozygous k-mer peak (step 1), as 35-75x was for L. flavolineata's 54x.
# Output: 03b_haplotypes/allele_fractions.txt
#$ -N vc03b_haps
#$ -pe smp 16
#$ -l mem=4G
#$ -l h_rt=12:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
D=$BASE/03b_haplotypes; OLD=$BASE/03_qc/old_assembly.fa
require minimap2 samtools "$HIFI:step 0" "$OLD:step 0" "$BASE/01_kmers/genome_size.txt:step 1"
mkdir -p "$D"; cd "$D"

[ -s "$OLD.fai" ] || run samtools samtools faidx "$OLD"
if [ ! -s reads_vs_old.bam ]; then   # written under another name first, so a run cut short is never taken as done
  run minimap2 minimap2 -ax map-hifi -t "$THREADS" "$OLD" "$HIFI" 2> minimap2.log \
    | run samtools samtools sort -@ 4 -m 2G -T "$D/sorttmp" -o reads_vs_old.part.bam -
  mv reads_vs_old.part.bam reads_vs_old.bam
fi
[ -s reads_vs_old.bam.bai ] || run samtools samtools index reads_vs_old.bam

sort -k2,2nr "$OLD.fai" | head -3 | cut -f1 > regions.txt
hom=$(awk '/homozygous peak used/ {gsub("x", "", $4); print $4}' "$BASE/01_kmers/genome_size.txt")
[ -n "$hom" ] || { echo "no homozygous peak in 01_kmers/genome_size.txt"; exit 1; }
echo "homozygous peak ${hom}x: sites at depth $((hom * 65 / 100))-$((hom * 140 / 100))x"
echo "scaffolds: $(tr '\n' ' ' < regions.txt)"
while read -r r; do
  run samtools samtools mpileup -f "$OLD" -r "$r" -q 20 -Q 20 -B --no-output-ins --no-output-del --no-output-ends reads_vs_old.bam
done < regions.txt | python3 "$BASE/scripts/helpers/allele_fractions.py" --depth-min $((hom * 65 / 100)) --depth-max $((hom * 140 / 100)) | tee allele_fractions.txt
