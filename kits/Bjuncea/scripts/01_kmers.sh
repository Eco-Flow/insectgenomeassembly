#!/bin/bash -l
# Step 1. k-mer database (for Merqury), k-mer spectrum, GenomeScope2 and a genome-size estimate that keeps the satellite.
#$ -N bj01_kmers
#$ -pe smp 8
#$ -l mem=12G
#$ -l h_rt=12:00:00
#$ -l tmpfs=10G
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
cd "$BASE/01_kmers"
require meryl genomescope2 "$HIFI:step 0" "$SAT:part of the kit, in reference/; copy the kit to Myriad again"

if [ ! -d reads.meryl ]; then   # counted under another name, so a count cut short is never taken as done
  rm -rf reads.meryl.part
  run meryl meryl count k=21 threads="$THREADS" memory=80 "$HIFI" output reads.meryl.part
  mv reads.meryl.part reads.meryl
fi
run meryl meryl histogram reads.meryl > reads.hist

# GenomeScope2: heterozygosity and model fit (it ignores much of the very high-copy satellite)
run genomescope2 genomescope2 -i reads.hist -o genomescope -k 21 -p 2 -n bjun

# Simple size estimate that keeps every k-mer: total k-mers / homozygous peak
python3 "$BASE/scripts/helpers/genome_size_from_hist.py" reads.hist | tee genome_size.txt

# Satellite fraction in a 5% sample of reads (the assembly target; was 7.8% vs 15.6% in the old assembly)
python3 "$BASE/scripts/helpers/satellite_kmer_fraction.py" "$SAT" "$HIFI" --every 20 | tee satellite_fraction_reads.txt
