#!/bin/bash -l
# Step 0b: alternative to copying the Omni-C reads from the Mac. The run is public on NCBI SRA (SRR41179205,
# released 14 Oct 2026; 53,548,320 pairs). Step 0 (scripts/00_setup.sh) downloads it when the FASTQ files aren't in
# reads/. Then, from ~/Scratch/Bjuncea_reassembly:  qsub scripts/00b_omnic_from_sra.sh
# fasterq-dump is tried first; if it fails, the slower fastq-dump is used instead.
# The BioContainers sra-tools image segfaulted on Myriad (22 Oct), so NCBI's own binaries (sratoolkit.*linux64 in
# $BASE, unpacked by step 0) are used when present, and the container otherwise.
#$ -N bj00b_sra
#$ -pe smp 4
#$ -l mem=4G
#$ -l h_rt=8:00:00
#$ -l tmpfs=60G
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
cd "$BASE/reads"
[ -s SRR41179205.sra ] || { echo "Missing reads/SRR41179205.sra: run step 0 (scripts/00_setup.sh) first"; exit 1; }

# sra-tools 3.x can crash in containers without a user config: give it one with a GUID
mkdir -p "$HOME/.ncbi"
[ -s "$HOME/.ncbi/user-settings.mkfg" ] || \
  printf '/LIBS/GUID = "%s"\n' "$(cat /proc/sys/kernel/random/uuid)" > "$HOME/.ncbi/user-settings.mkfg"

SRA_BIN=$(ls -d "$BASE"/sratoolkit.*linux64/bin 2>/dev/null | head -1 || true)
sra() { if [ -n "$SRA_BIN" ]; then "$SRA_BIN/$1" "${@:2}"; else run sra-tools "$@"; fi; }
echo "== sra-tools: ${SRA_BIN:-container}"

echo "== validating the download"
sra vdb-validate ./SRR41179205.sra 2>&1 | tail -5 || true

rm -rf sra_dump; mkdir -p sra_dump
if sra fasterq-dump --split-3 --threads "$THREADS" --temp "${TMPDIR:-.}" -O sra_dump ./SRR41179205.sra; then
  f1=$(ls sra_dump/*_1.fastq); f2=$(ls sra_dump/*_2.fastq)
  gzip -c "$f1" > Bjuncea_OmniC_R1.fastq.gz &
  gzip -c "$f2" > Bjuncea_OmniC_R2.fastq.gz &
  wait
else
  echo "== fasterq-dump failed; using fastq-dump (single-threaded, slower)"
  rm -rf sra_dump; mkdir -p sra_dump
  sra fastq-dump --split-3 --gzip -O sra_dump ./SRR41179205.sra
  mv sra_dump/*_1.fastq.gz Bjuncea_OmniC_R1.fastq.gz
  mv sra_dump/*_2.fastq.gz Bjuncea_OmniC_R2.fastq.gz
fi

n1=$(( $(gzip -dc Bjuncea_OmniC_R1.fastq.gz | wc -l) / 4 ))
n2=$(( $(gzip -dc Bjuncea_OmniC_R2.fastq.gz | wc -l) / 4 ))
echo "read pairs: R1 $n1, R2 $n2 (expected 53548320)"
[ "$n1" -eq "$n2" ] || { echo "R1 and R2 differ"; exit 1; }
rm -rf sra_dump
ls -lh Bjuncea_OmniC_R1.fastq.gz Bjuncea_OmniC_R2.fastq.gz
