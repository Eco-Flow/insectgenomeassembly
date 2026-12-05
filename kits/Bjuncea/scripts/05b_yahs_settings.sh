#!/bin/bash -l
# Step 5b (optional). Rerun YaHS with other settings and compare how far each gets, before curating.
# Scaffolds only (no .hic files). Pick a setting, then rebuild step 5 with it:
#   qsub -v YAHS_OPTS="-q 40 --no-contig-ec" scripts/05_yahs.sh
# Settings tried:
#   -q 40          use only pairs with MAPQ >= 40 on both sides, as in the step 4 stats. YaHS's default (10) also takes
#                  repeat and satellite pairs that pairtools left undeduplicated.
#   --no-contig-ec do not let YaHS break the HiFi contigs. Its breaks follow dips in Hi-C coverage, which satellite
#                  arrays cause on their own; real misjoins can still be cut by hand in Juicebox.
#$ -N bj05b_yahs_set
#$ -pe smp 4
#$ -l mem=8G
#$ -l h_rt=8:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
D=$BASE/05b_yahs_settings; mkdir -p "$D"; cd "$D"
C=$BASE/04_omnic/contigs.fa
require yahs "$C:step 4" "$BASE/04_omnic/omnic_namesorted.bam:step 4"

while read -r label opts; do
  [ -s "$label/yahs_scaffolds_final.agp" ] && continue
  mkdir -p "$label"
  run yahs yahs $opts -o "$label/yahs" "$C" "$BASE/04_omnic/omnic_namesorted.bam" > "$label/yahs.log" 2>&1
done <<'EOF'
q40 -q 40
noec --no-contig-ec
q40_noec -q 40 --no-contig-ec
EOF

# one row per setting; "default" is the step 5 run
summ() {  # summ <label> <folder with yahs_scaffolds_final.agp>
  awk -v lab="$1" '
    /^#/ { next }
    $5=="N" || $5=="U" { joins++ }
    $5=="W" { pieces[$6]++; len[$1]+=$3-$2+1 }
    $5!="W" { len[$1]+=$3-$2+1 }
    END { for (c in pieces) breaks+=pieces[c]-1
          for (s in len) print lab, len[s], joins+0, breaks+0 }' "$2/yahs_scaffolds_final.agp" \
  | sort -k2,2nr | awk '{L[NR]=$2; t+=$2; if ($2>=1e6) {m++; ms+=$2}; lab=$1; j=$3; b=$4}
      END { for (i=1; i<=NR; i++) { c+=L[i]; if (c>=t/2) { n50=L[i]; k=i; break } }
            printf "%s\t%d\t%d\t%d\t%.2f\t%d\t%.2f\t%d\t%.1f\n", lab, NR, j, b, n50/1e6, k, L[1]/1e6, m, ms/1e6 }'
}
{ printf "setting\tscaffolds\tjoins\tcontig_breaks\tN50_Mb\tN50_num\tlargest_Mb\tscaffolds_>=1Mb\tMb_in_>=1Mb\n"
  summ default "$BASE/05_yahs"
  for label in q40 noec q40_noec; do summ "$label" "$label"; done; } | tee summary.tsv
