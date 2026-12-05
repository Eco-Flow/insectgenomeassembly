#!/bin/bash -l
# Step 0. Setup, submitted as a job (container pulls can use more memory than a login node allows):
#   cd ~/Scratch/Bjuncea_reassembly && mkdir -p logs && qsub scripts/00_setup.sh
# Pulls the containers, copies the HiFi reads from the RDSS (from ENA if /rdss can't be read), downloads the Omni-C run
# from SRA unless its FASTQ files are already in reads/ (step 0b turns it into FASTQ), NCBI's sra-tools (the
# BioContainers image segfaults on Myriad) and the BUSCO lineage, and unpacks the old assembly. Anything already in place
# is skipped, so it can be rerun. Copies and downloads go to a .part file first, so an interrupted one is never taken as done.
# The log first says whether the node can read /rdss and reach the internet, and ends with a list of anything it could
# not get. Only those items need a login node (where /rdss is mounted), with the same script:
#   bash scripts/00_setup.sh                    copies, downloads and unpacks; pulls no containers
#   PULL_ON_LOGIN=1 bash scripts/00_setup.sh    also pulls containers: only if the job found no internet
#$ -N bj00_setup
#$ -pe smp 4
#$ -l mem=6G
#$ -l h_rt=8:00:00
#$ -l tmpfs=15G
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
cd "$BASE"
mkdir -p logs reads containers busco_downloads 01_kmers 02_hifiasm 03_qc 04_omnic 05_yahs 06_tracks 07_final 08_liftoff
HIC_SRR=SRR41179205   # Omni-C on NCBI SRA (released 14 Oct 2026)

JOB=${JOB_ID:-${SLURM_JOB_ID:-}}
MISSING=()
need() { MISSING+=("$1"); echo "   not done: $1"; }
online() { local c; c=$(curl -s -m 20 -o /dev/null -w '%{http_code}' "$1" 2>/dev/null || true); [ -n "$c" ] && [ "$c" != 000 ]; }
get() { rm -f "$2.part"; wget -q -O "$2.part" "$1" && mv "$2.part" "$2"; }   # get <url> <file>

NET=; online https://quay.io/v2/ && online https://ftp.sra.ebi.ac.uk/ && NET=1
RD=; [ -r "$HIFI_RDSS" ] && RD=1
if [ -n "$JOB" ]; then where="job $JOB"; else where="login node"; fi
echo "== $(hostname) ($where): /rdss readable: ${RD:-no}; internet: ${NET:-no}"

echo "== containers"
PULL=; { [ -n "$JOB" ] || [ -n "${PULL_ON_LOGIN:-}" ]; } && PULL=1
if [ -n "$JOB" ] && [ -n "${TMPDIR:-}" ]; then   # build on the node's local disk; cached layers go when the job ends
  export APPTAINER_TMPDIR=$TMPDIR SINGULARITY_TMPDIR=$TMPDIR APPTAINER_CACHEDIR=$TMPDIR/cache SINGULARITY_CACHEDIR=$TMPDIR/cache
fi
while read -r name uri; do
  [ -z "$name" ] || [ -s "containers/$name.sif" ] && continue
  if [ -z "$PULL" ]; then need "container $name (pulled by the job)"; continue; fi
  if [ -z "$NET" ]; then need "container $name"; continue; fi
  rm -f "containers/$name.sif.part"
  # absolute path: on Myriad compute nodes apptainer reads a relative output path from its pull folder (~/Scratch/.singularity/pull)
  if $CT pull "$SIF/$name.sif.part" "docker://$uri" < /dev/null; then mv "containers/$name.sif.part" "containers/$name.sif"
  else need "container $name (pull failed; see above)"; fi
done < <(grep -v '^#' scripts/containers.txt)

echo "== HiFi reads"
if [ ! -s "$HIFI" ]; then
  if [ -n "$RD" ]; then
    if cp "$HIFI_RDSS" "$HIFI.part"; then mv "$HIFI.part" "$HIFI"; else need "HiFi reads (copy from /rdss failed)"; fi
  elif [ -n "$NET" ]; then
    echo "   /rdss not readable here; downloading from ENA (13 GB)"; get "$HIFI_ENA" "$HIFI" || need "HiFi reads (ENA download failed)"
  else need "HiFi reads"; fi
fi

echo "== Omni-C reads (FASTQ copied from the Mac, or the SRA run $HIC_SRR for step 0b)"
if [ ! -s "$HIC1" ] && [ ! -s "reads/$HIC_SRR.sra" ]; then
  if [ -n "$NET" ]; then get "https://sra-pub-run-odp.s3.amazonaws.com/sra/$HIC_SRR/$HIC_SRR" "reads/$HIC_SRR.sra" || need "$HIC_SRR.sra (download failed)"
  else need "$HIC_SRR.sra"; fi
fi

echo "== NCBI sra-tools, for step 0b"
if [ ! -s "$HIC1" ] && ! ls -d "$BASE"/sratoolkit.*linux64/bin > /dev/null 2>&1; then
  if [ -n "$NET" ] && get https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/current/sratoolkit.current-centos_linux64.tar.gz sratoolkit.tar.gz; then
    if tar xzf sratoolkit.tar.gz; then rm -f sratoolkit.tar.gz; else need "NCBI sra-tools (unpack failed)"; fi
  else need "NCBI sra-tools"; fi
fi

echo "== BUSCO lineage"
if [ ! -d "$BUSCO_LINEAGE" ]; then
  if [ -n "$NET" ] && [ -s containers/busco.sif ]; then
    run busco busco --download_path "$BASE/busco_downloads" --download hymenoptera_odb10 || need "BUSCO lineage (download failed)"
  else need "BUSCO lineage hymenoptera_odb10"; fi
fi

echo "== old assembly (for comparison)"
if [ ! -s 03_qc/old_assembly.fa ]; then
  if [ -r "$OLD_ASM" ] && gzip -dc "$OLD_ASM" > 03_qc/old_assembly.fa.part; then mv 03_qc/old_assembly.fa.part 03_qc/old_assembly.fa
  else need "old_assembly.fa (from $OLD_ASM)"; fi
fi
[ -s "$OLD_GFF" ] || need "V2 annotation $OLD_GFF (used in step 8)"

ls -lh reads containers
if [ ${#MISSING[@]} -gt 0 ]; then
  echo "== NOT DONE (${#MISSING[@]}):"; printf '   %s\n' "${MISSING[@]}"
  echo "Get these on a login node with: bash scripts/00_setup.sh (it pulls no containers there; if containers are listed"
  echo "because this node had no internet: PULL_ON_LOGIN=1 bash scripts/00_setup.sh). Then resubmit any step that failed."
  exit 1
fi
echo "Setup done."
