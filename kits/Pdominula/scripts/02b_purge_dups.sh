#!/bin/bash -l
# Step 2b. Haplotype duplicates out of the Flye contigs with purge_dups 1.2.6 (Flye can keep both copies where the two
# haplotypes differ). Read depth from the step 2 reads. -e: only duplicates at contig ends are removed, so no contig is cut
# in the middle (misjoins are left to the Hi-C tests of step 6b). Writes purged.fa (scaffolded from step 4) and hap.fa.
# Check the cut-offs against the depth histogram (PB.stat): purge_dups sets them automatically and can misplace them.
#$ -N pd02b_purge
#$ -pe smp 16
#$ -l mem=4G
#$ -l h_rt=24:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
cd "$BASE/02_flye"
require minimap2 purge_dups samtools seqkit "$BASE/02_flye/flye.fa:step 2" "$CLR_SEL:step 2"

[ -s reads_vs_flye.paf.gz ] || { run minimap2 minimap2 -x map-pb -t "$THREADS" flye.fa "$CLR_SEL" | gzip -1 > reads_vs_flye.paf.tmp.gz \
                                 && mv reads_vs_flye.paf.tmp.gz reads_vs_flye.paf.gz; }
run purge_dups pbcstat reads_vs_flye.paf.gz                 # PB.base.cov, PB.stat
run purge_dups calcuts PB.stat > cutoffs 2> calcuts.log
run purge_dups split_fa flye.fa > flye.split.fa
run minimap2 minimap2 -x asm5 -DP -t "$THREADS" flye.split.fa flye.split.fa | gzip -1 > flye.split.self.paf.gz
run purge_dups purge_dups -2 -T cutoffs -c PB.base.cov flye.split.self.paf.gz > dups.bed 2> purge_dups.log
# rule: purging never removes a chromosome end (helpers/purge_keep_telomeres.py); overruled entries in dups.overruled.txt
python3 "$BASE/scripts/helpers/contig_telomeres.py" flye.fa "$TELO_G" --bed flye.telomeres.bed > flye.telomeres.txt
python3 "$BASE/scripts/helpers/purge_keep_telomeres.py" dups.bed flye.telomeres.bed flye.fa.fai > dups.kept.bed 2> dups.overruled.txt
cat dups.overruled.txt
run purge_dups get_seqs -e -p purged dups.kept.bed flye.fa
for f in purged.purged.fa purged.hap.fa; do [ -s "$f" ] && mv "$f" "${f#purged.}"; done   # names differ between versions
[ -s purged.fa ] || { echo "get_seqs wrote no purged.fa"; ls; exit 1; }
run samtools samtools faidx purged.fa

echo "cut-offs (low, het/hom transition, high...):"; cat cutoffs
echo "removed, by type:"; cut -f4 dups.kept.bed | sort | uniq -c
run seqkit seqkit stats -a -T flye.fa purged.fa hap.fa
