#!/bin/bash -l
# Step 0. Setup, submitted as a job (container pulls can use more memory than a login node allows):
#   cd ~/Scratch/Pdominula_reassembly && mkdir -p logs && qsub scripts/00_setup.sh
# Gets the containers, the CLR subreads (copied from the RDSS, 36 GB; from ENA if /rdss can't be read), the Omni-C reads
# as FASTQ from ENA (8.3 GB) and the BUSCO lineage, and unpacks the old assembly, its contigs and the V2 annotation.
# Anything already in place is skipped, so it can be resubmitted.
#  - Containers: one that another kit on Scratch (SHARE_FROM in config.sh) lists with the same name and image tag is
#    hard-linked from there (no copy, no download); the rest are pulled. A failed pull's message goes to containers/.
#  - Downloads: a download that stops early is resumed, in this run or the next. A file is used only once it has ENA's
#    size and ENA's md5. A complete file that fails the md5 check is downloaded once more; if that fails too, both md5s
#    are listed.
# Until 7 Nov 2026 the Omni-C reads came from SRA as a .sra file (step 0b); both SRA toolkits failed on Myriad.
# The log first says whether the node can read /rdss and reach the internet, and ends with a list of anything it could
# not get.
#$ -N pd00_setup
#$ -pe smp 4
#$ -l mem=6G
#$ -l h_rt=12:00:00
#$ -l tmpfs=15G
#$ -cwd
#$ -j y
#$ -o logs/
set -euo pipefail
source scripts/config.sh
cd "$BASE"
mkdir -p logs reads containers busco_downloads 01_kmers 02_flye 03_qc 04_omnic 05_yahs 06_tracks 07_final 08_liftoff

JOB=${JOB_ID:-${SLURM_JOB_ID:-}}
MISSING=()
need() { MISSING+=("$1"); echo "   not done: $1"; }
online() { local c; c=$(curl -s -m 20 -o /dev/null -w '%{http_code}' "$1" 2>/dev/null || true); [ -n "$c" ] && [ "$c" != 000 ]; }

NET=; online https://quay.io/v2/ && online https://ftp.sra.ebi.ac.uk/ && NET=1
RD=; [ -r "$CLR_RDSS" ] && [ -r "$OLD_ASM" ] && RD=1
if [ -n "$JOB" ]; then where="job $JOB"; else where="login node"; fi
echo "== $(hostname) ($where): /rdss readable: ${RD:-no}; internet: ${NET:-no}"

echo "== containers"
PULL=; { [ -n "$JOB" ] || [ -n "${PULL_ON_LOGIN:-}" ]; } && PULL=1
if [ -n "$JOB" ] && [ -n "${TMPDIR:-}" ]; then   # build on the node's local disk; cached layers go when the job ends
  export APPTAINER_TMPDIR=$TMPDIR SINGULARITY_TMPDIR=$TMPDIR APPTAINER_CACHEDIR=$TMPDIR/cache SINGULARITY_CACHEDIR=$TMPDIR/cache
fi
shared_sif() {  # shared_sif <name> <image>: the same image in another kit, if one lists it under the same name and tag
  local k
  for k in $SHARE_FROM; do
    [ -s "$k/containers/$1.sif" ] && [ -r "$k/scripts/containers.txt" ] || continue
    if awk -v n="$1" -v u="$2" '$1==n && $2==u {f=1} END {exit !f}' "$k/scripts/containers.txt"; then
      echo "$k/containers/$1.sif"; return 0
    fi
  done
  return 1
}
while read -r name uri; do
  [ -z "$name" ] || [ -s "containers/$name.sif" ] && continue
  if src=$(shared_sif "$name" "$uri"); then
    if ln "$src" "containers/$name.sif" 2>/dev/null \
       || { cp "$src" "containers/$name.sif.part" && mv "containers/$name.sif.part" "containers/$name.sif"; }; then
      echo "   $name: from ${src%/containers/*} (same image tag)"; continue
    fi
  fi
  if [ -z "$PULL" ]; then need "container $name (pulled by the job)"; continue; fi
  if [ -z "$NET" ]; then need "container $name"; continue; fi
  rm -f "containers/$name.sif.part"
  # absolute path: on Myriad compute nodes apptainer reads a relative output path from its pull folder (~/Scratch/.singularity/pull)
  if $CT pull "$SIF/$name.sif.part" "docker://$uri" < /dev/null > "containers/$name.pull.log" 2>&1; then
    mv "containers/$name.sif.part" "containers/$name.sif"; rm -f "containers/$name.pull.log"; echo "   $name: pulled"
  else
    rm -f "containers/$name.sif.part"
    need "container $name (pull failed: $(grep -m1 -E 'FATAL|ERROR' "containers/$name.pull.log" | cut -c1-250); all of it in containers/$name.pull.log)"
  fi
done < <(grep -v '^#' scripts/containers.txt)

fsize() { if [ -e "$1" ]; then wc -c < "$1" | tr -d ' '; else echo 0; fi; }
fetch_checked() {  # fetch_checked <url> <file> <md5> <bytes>
  local url=$1 out=$2 md5=$3 bytes=$4 dl=$2.dl f try n size m sums=
  f=$(basename "$out")
  [ -s "$out" ] && return 0
  if [ -z "$NET" ]; then need "$f"; return 0; fi
  for try in 1 2; do
    for n in 1 2 3 4 5 6 7 8 9 10; do   # curl -C - carries on from the end of a partial .dl, from this run or an earlier one
      size=$(fsize "$dl"); [ "$size" -ge "$bytes" ] && break
      if [ "$n" -gt 1 ]; then echo "   $f: stopped at $size of $bytes bytes; resuming in 1 min"; sleep 60; fi
      curl -sS -f -L -C - --speed-limit 100000 --speed-time 300 -o "$dl" "$url" || true
    done
    size=$(fsize "$dl")
    if [ "$size" -ne "$bytes" ]; then
      [ "$size" -gt "$bytes" ] && rm -f "$dl"
      need "$f ($size of $bytes bytes after 10 attempts; resubmit to carry on)"; return 0
    fi
    m=$(md5sum < "$dl" | cut -d' ' -f1)
    if [ "$m" = "$md5" ]; then mv "$dl" "$out"; echo "   $f: $bytes bytes, md5 OK"; return 0; fi
    echo "   $f: all $bytes bytes, but md5 $m (ENA: $md5); deleted"; sums="$sums $m"; rm -f "$dl"
  done
  need "$f (two complete downloads failed the md5 check:$sums; ENA: $md5)"
}

echo "== PacBio CLR subreads (36 GB)"
if [ ! -s "$CLR" ]; then
  if [ -n "$RD" ]; then
    if cp "$CLR_RDSS" "$CLR.part"; then mv "$CLR.part" "$CLR"; else need "CLR subreads (copy from /rdss failed)"; fi
  else
    echo "   /rdss not readable here; downloading from ENA (44 GB)"; fetch_checked "$CLR_ENA" "$CLR" "$CLR_ENA_MD5" "$CLR_ENA_BYTES"
  fi
fi

echo "== Omni-C reads from ENA ($HIC_SRR; 3.9 + 4.4 GB)"
fetch_checked "$HIC1_ENA" "$HIC1" "$HIC1_MD5" "$HIC1_BYTES"
fetch_checked "$HIC2_ENA" "$HIC2" "$HIC2_MD5" "$HIC2_BYTES"

echo "== BUSCO lineage"
if [ ! -d "$BUSCO_LINEAGE" ]; then
  if [ -n "$NET" ] && [ -s containers/busco.sif ]; then
    run busco busco --download_path "$BASE/busco_downloads" --download hymenoptera_odb10 || need "BUSCO lineage (download failed)"
  else need "BUSCO lineage hymenoptera_odb10"; fi
fi

echo "== old assembly, its contigs and the V2 annotation"
unpack() {  # unpack <file.gz> <out>
  [ -s "$2" ] && return 0
  if [ -r "$1" ] && gzip -dc "$1" > "$2.part"; then mv "$2.part" "$2"; else need "$(basename "$2") (from $1)"; fi
}
unpack "$OLD_ASM" 03_qc/old_assembly.fa
unpack "$OLD_CTG" 03_qc/old_contigs.fa
unpack "$OLD_GFF.gz" "$OLD_GFF"
if [ -s 03_qc/old_assembly.fa ]; then
  echo "md5 old assembly: $(md5sum < 03_qc/old_assembly.fa | cut -d' ' -f1) (Mac copy used in the paper: 9ddac5c6117537d8409f4fb2ddc5fffc)"
fi
if [ -s "$OLD_GFF" ]; then
  echo "md5 V2 annotation: $(md5sum < "$OLD_GFF" | cut -d' ' -f1) (expected c25f14a90d5ea81c6b7dd8574abce42f)"
fi

ls -lh reads containers
if [ ${#MISSING[@]} -gt 0 ]; then
  echo "== NOT DONE (${#MISSING[@]}):"; printf '   %s\n' "${MISSING[@]}"
  if [ -n "$JOB" ] && [ -n "$NET" ]; then
    echo "This node reached the internet, so resubmit the job (qsub scripts/00_setup.sh): it keeps what is done and"
    echo "carries on with partial downloads. Then resubmit the steps held behind it."
  else
    echo "Get these on a login node with: bash scripts/00_setup.sh (it pulls no containers there; /rdss is mounted there; if"
    echo "containers are listed because this node had no internet: PULL_ON_LOGIN=1 bash scripts/00_setup.sh). Then resubmit"
    echo "the held steps."
  fi
  exit 1
fi
echo "Setup done."
