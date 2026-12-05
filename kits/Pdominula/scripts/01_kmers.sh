#!/bin/bash -l
# Step 1. k-mer database for Merqury, k-mer spectrum, GenomeScope2 and a genome-size estimate, from the Omni-C reads: the
# CLR subreads are too error-prone for k-mers (about 1 base in 8 wrong). Omni-C coverage is less even than whole-genome
# sequencing, so read the size and heterozygosity as approximate; QV and completeness are still comparable between
# assemblies, because every assembly is measured against the same reads.
#$ -N pd01_kmers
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
require meryl genomescope2 "$HIC1:step 0" "$HIC2:step 0"

if [ ! -d reads.meryl ]; then   # counted under another name, so a count cut short is never taken as done
  rm -rf reads.meryl.part
  run meryl meryl count k=21 threads="$THREADS" memory=80 "$HIC1" "$HIC2" output reads.meryl.part
  mv reads.meryl.part reads.meryl
fi
run meryl meryl histogram reads.meryl > reads.hist
run genomescope2 genomescope2 -i reads.hist -o genomescope -k 21 -p 2 -n pdom
python3 "$BASE/scripts/helpers/genome_size_from_hist.py" reads.hist | tee genome_size.txt
