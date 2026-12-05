#!/bin/bash -l
# Step 2b. purge_dups on each candidate for a single-copy contig set: the hifiasm HiFi-only primary (step 2) and the
# Flye contigs (step 2c, when present). HiFi read depth along each contig, plus the contigs aligned to each other, mark
# sequence that is present twice; the copy with lower read depth goes to hap.fa, the rest to purged.fa. The cut-offs
# are purge_dups' own (calcuts), printed below; the depth histogram is in PB.stat. Each set is done once.
# Rule (9 Nov 2026): purging never removes a telomere-capped end of a contig >= 100 kb unless the whole contig goes
# and the contig it duplicates has a capped end of its own (helpers/purge_keep_telomeres.py).
# Cut-offs from the k-mers (10 Nov 2026), set hifiasm_primary_kmercut: calcuts guesses the one-copy and two-copy read
# depths from the contigs, assuming one diploid. These reads come from several wasps (step 3b), so each region's reads
# are split over 2-4 contig copies; calcuts put two-copy depth at 18x and the boundary there, and copies at 20-40x
# stayed (hifiasm_primary: 425 Mb, 26.5% duplicated BUSCOs). The kmercut set takes the depths from the read k-mers
# instead (step 1: homozygous peak 54x): boundary between one and two copies at 3/4 of the peak (40x), upper limit 3x
# the peak, lower limit 5x. Flye (step 2c) did not merge the wasps' versions (2.1 Gb at 7x) and is not used further.
# Output: 02b_purged/<set>/purged.fa, compared in step 3.
#$ -N lf02b_purge
#$ -pe smp 16
#$ -l mem=4G
#$ -l h_rt=24:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
require minimap2 purge_dups samtools seqkit "$HIFI:step 0" "$BASE/02_hifiasm/$PREFIX.bp.p_ctg.fa:step 2" \
  "$BASE/01_kmers/genome_size.txt:step 1"
P=$BASE/02b_purged; mkdir -p "$P"; cd "$P"

purge() {  # purge <set> <contigs.fa> [calcuts|kmer] [set whose read alignments to reuse]  ->  $P/<set>/purged.fa, hap.fa
  local d=$P/$1 fa=$2 cut=${3:-calcuts} from=${4:-} f hom
  if [ -s "$d/purged.fa" ]; then echo "== $1: purged before"; return 0; fi
  echo "== $1: $fa (cut-offs: $cut)"; mkdir -p "$d"; cd "$d"
  if [ ! -s reads.paf.gz ] && [ -n "$from" ] && [ -s "$P/$from/reads.paf.gz" ]; then ln -s "$P/$from/reads.paf.gz" reads.paf.gz; fi
  if [ ! -s reads.paf.gz ]; then
    run minimap2 minimap2 -x map-hifi -t "$THREADS" "$fa" "$HIFI" | gzip -1 > reads.part.paf.gz
    mv reads.part.paf.gz reads.paf.gz
  fi
  run purge_dups pbcstat reads.paf.gz                    # PB.base.cov, PB.stat
  if [ "$cut" = kmer ]; then   # depths from the read k-mers (step 1), not from the contigs: see the header
    hom=$(awk '/homozygous peak used/ {gsub("x", "", $4); print $4}' "$BASE/01_kmers/genome_size.txt")
    [ -n "$hom" ] || { echo "no homozygous peak in 01_kmers/genome_size.txt"; exit 1; }
    echo "   homozygous peak ${hom}x: boundary $((hom * 3 / 4))x, upper $((hom * 3))x"
    run purge_dups calcuts -l 5 -m $((hom * 3 / 4)) -u $((hom * 3)) PB.stat > cutoffs 2> calcuts.log
  else
    run purge_dups calcuts PB.stat > cutoffs 2> calcuts.log
  fi
  run purge_dups split_fa "$fa" > split.fa
  run minimap2 minimap2 -x asm5 -DP -t "$THREADS" split.fa split.fa | gzip -1 > split.self.paf.gz
  run purge_dups purge_dups -2 -T cutoffs -c PB.base.cov split.self.paf.gz > dups.bed 2> purge_dups.log
  # rule: purging never removes a chromosome end (helpers/purge_keep_telomeres.py); overruled entries in dups.overruled.txt
  [ -s "$fa.fai" ] || run samtools samtools faidx "$fa"
  python3 "$BASE/scripts/helpers/contig_telomeres.py" "$fa" "$TELO_G" --bed contigs.telomeres.bed > contigs.telomeres.txt
  python3 "$BASE/scripts/helpers/purge_keep_telomeres.py" dups.bed contigs.telomeres.bed "$fa.fai" > dups.kept.bed 2> dups.overruled.txt
  cat dups.overruled.txt
  run purge_dups get_seqs -e -p purged dups.kept.bed "$fa"
  for f in purged.purged.fa purged.hap.fa; do [ -s "$f" ] && mv "$f" "${f#purged.}"; done   # names differ between versions
  [ -s purged.fa ] || { echo "get_seqs wrote no purged.fa"; ls; exit 1; }
  run samtools samtools faidx purged.fa
  echo "cut-offs (low, het/hom transition, high...): $(cat cutoffs)"
  echo "removed, by type:"; cut -f4 dups.kept.bed | sort | uniq -c
  rm -f split.fa split.self.paf.gz
  cd "$P"
}

purge hifiasm_primary "$BASE/02_hifiasm/$PREFIX.bp.p_ctg.fa"
purge hifiasm_primary_kmercut "$BASE/02_hifiasm/$PREFIX.bp.p_ctg.fa" kmer hifiasm_primary
if [ -s "$BASE/02c_flye/flye.fa" ]; then purge flye "$BASE/02c_flye/flye.fa"
else echo "== flye: no contigs from step 2c, so nothing to purge"; fi

for s in hifiasm_primary hifiasm_primary_kmercut flye; do
  fs=(); for f in "$s/purged.fa" "$s/hap.fa"; do [ -s "$f" ] && fs+=("$f"); done
  if [ ${#fs[@]} -gt 0 ]; then run seqkit seqkit stats -a -T "${fs[@]}"; fi
done
