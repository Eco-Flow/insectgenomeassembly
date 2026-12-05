#!/bin/bash -l
# Step 3. Compare the new contig sets with the old assembly before choosing what to scaffold.
# Per assembly: size and N50 (seqkit), telomere-capped
# contig ends and T2T contigs, internal telomere arrays, BUSCO, mitochondrial contigs.
# Merqury: QV, k-mer completeness and copy-number spectra (shows duplicated haplotypes).
#$ -N lf03_qc
#$ -pe smp 8
#$ -l mem=8G
#$ -l h_rt=24:00:00
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
Q=$BASE/03_qc; H=$BASE/02_hifiasm; cd "$Q"
require seqkit minimap2 busco merqury "$H/$PREFIX.hic.hap1.p_ctg.fa:step 2" "$H/$PREFIX.hic.hap2.p_ctg.fa:step 2" \
  "$H/$PREFIX.hic.p_ctg.fa:step 2" "$H/$PREFIX.bp.p_ctg.fa:step 2" "$Q/old_assembly.fa:step 0" "$BUSCO_LINEAGE:step 0" \
  "$BASE/01_kmers/reads.meryl:step 1" "$MITO:part of the kit, in reference/; copy the kit to Myriad again"

declare -A ASM=(
  [hap1]=$H/$PREFIX.hic.hap1.p_ctg.fa
  [hap2]=$H/$PREFIX.hic.hap2.p_ctg.fa
  [hic_primary]=$H/$PREFIX.hic.p_ctg.fa
  [hifi_only_primary]=$H/$PREFIX.bp.p_ctg.fa
  [old]=$Q/old_assembly.fa
)
# single-copy candidates made after the first run (7 Nov 2026: the hifiasm sets were 2.4x the genome size), when present
EXTRA=(flye hifiasm_purged flye_purged hifiasm_kmercut)
for x in "flye:$BASE/02c_flye/flye.fa" "hifiasm_purged:$BASE/02b_purged/hifiasm_primary/purged.fa" "flye_purged:$BASE/02b_purged/flye/purged.fa" \
         "hifiasm_kmercut:$BASE/02b_purged/hifiasm_primary_kmercut/purged.fa"; do
  if [ -s "${x#*:}" ]; then ASM[${x%%:*}]=${x#*:}; fi
done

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
mq haps haps "${ASM[hap1]}" "${ASM[hap2]}"
mq hifi_only_primary primary "${ASM[hifi_only_primary]}"
mq old old "${ASM[old]}"
for n in "${EXTRA[@]}"; do if [ -n "${ASM[$n]:-}" ]; then mq "$n" "$n" "${ASM[$n]}"; fi; done

{ mq_row hap1 "${ASM[hap1]}" merqury/haps haps
  mq_row hap2 "${ASM[hap2]}" merqury/haps haps
  mq_row hifi_only_primary "${ASM[hifi_only_primary]}" merqury/hifi_only_primary primary
  mq_row old "${ASM[old]}" merqury/old old
  for n in "${EXTRA[@]}"; do if [ -n "${ASM[$n]:-}" ]; then mq_row "$n" "${ASM[$n]}" "merqury/$n" "$n"; fi; done; } > merqury_summary.tsv

python3 "$BASE/scripts/helpers/qc_table.py" "$Q" | grep -v "satellite_fraction_reads" | tee qc_summary.tsv
echo "(satellite_12mer_% is NA here: L. flavolineata has no satellite rule; see 06_tracks/contigs.trf_periods.tsv)"
