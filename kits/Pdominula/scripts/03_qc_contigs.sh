#!/bin/bash -l
# Step 3. Compare the new contig sets with the old assembly and its contigs before choosing what to scaffold.
# Per assembly: size and N50 (seqkit), telomere-capped contig ends and T2T contigs, internal telomere arrays, BUSCO,
# mitochondrial contigs. Merqury against the Omni-C k-mers (step 1): QV, completeness and copy-number spectra.
# For reference, by the same telomere rules: old assembly 0 of 42 chromosome ends capped; Dovetail's wtdbg2 contigs 3 of
# 214 ends; the public Nanopore contigs GCF_049000335.1 33 of 160 ends (Reassembly_2026-10/other_species_telomeres).
#$ -N pd03_qc
#$ -pe smp 8
#$ -l mem=8G
#$ -l h_rt=24:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
Q=$BASE/03_qc; F=$BASE/02_flye; cd "$Q"
require seqkit minimap2 busco merqury "$F/flye.fa:step 2" "$F/purged.fa:step 2b" "$Q/old_contigs.fa:step 0" \
  "$Q/old_assembly.fa:step 0" "$BUSCO_LINEAGE:step 0" "$BASE/01_kmers/reads.meryl:step 1" "$MITO:part of the kit, in reference/; copy the kit to Myriad again"

declare -A ASM=(
  [flye]=$F/flye.fa
  [purged]=$F/purged.fa
  [old_contigs]=$Q/old_contigs.fa
  [old]=$Q/old_assembly.fa
)

for name in "${!ASM[@]}"; do
  fa=${ASM[$name]}
  run seqkit seqkit stats -a -T "$fa" > "$name.seqkit.tsv"
  python3 "$BASE/scripts/helpers/contig_telomeres.py" "$fa" "$TELO_G" --bed "$name.telomeres.bed" > "$name.telomeres.txt"
  run minimap2 minimap2 -x asm20 -t "$THREADS" "$MITO" "$fa" 2>/dev/null \
    | awk '{span[$1]+=$4-$3; len[$1]=$2} END{for(c in span) if(span[c]/len[c]>0.5) print c, len[c]}' > "$name.mito_contigs.txt"
  [ "busco/$name/short_summary.specific.hymenoptera_odb10.$name.txt" -nt "$fa" ] || \
    run busco busco -i "$fa" -m genome -l "$BUSCO_LINEAGE" --offline -c "$THREADS" -o "$name" --out_path busco -f > "busco_$name.log" 2>&1
done

# Merqury (needs the MERQURY variable inside the container)
MQ=$($CT exec "$SIF/merqury.sif" bash -c 'dirname $(readlink -f $(which merqury.sh))')
export SINGULARITYENV_MERQURY=$MQ APPTAINERENV_MERQURY=$MQ
mq() {  # mq <dir> <prefix> <fasta>...: Merqury for one set. Skipped when its result is newer than the (first) contig set;
        # otherwise the folder is cleared first, because Merqury reuses a k-mer database it finds there from an older set
  local d=$1 p=$2; shift 2
  [ "merqury/$d/$p.qv" -nt "$1" ] && return 0
  rm -rf "merqury/$d"; mkdir -p "merqury/$d"; ( cd "merqury/$d" && run merqury merqury.sh "$BASE/01_kmers/reads.meryl" "$@" "$p" )
}
for name in flye purged old; do mq "$name" "$name" "${ASM[$name]}"; done
for name in flye purged old; do mq_row "$name" "${ASM[$name]}" "merqury/$name" "$name"; done > merqury_summary.tsv

python3 "$BASE/scripts/helpers/qc_table.py" "$Q" | grep -v "satellite_fraction_reads" | tee qc_summary.tsv
echo "(satellite_12mer_% is NA here: P. dominula has no satellite rule; see 06_tracks/contigs.trf_periods.tsv)"
