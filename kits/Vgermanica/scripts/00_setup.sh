#!/bin/bash -l
# Step 0. Setup, submitted as a job (container pulls can use more memory than a login node allows):
#   cd ~/Scratch/Vgermanica_reassembly && mkdir -p logs && qsub scripts/00_setup.sh
# Gets the containers, the HiFi and Hi-C reads from ENA, the published (old) assembly from NCBI and the BUSCO lineage.
# Anything already in place is skipped, so it can be resubmitted.
#  - Containers: one that another kit on Scratch (SHARE_FROM in config.sh) lists with the same name and image tag is
#    hard-linked from there (no copy, no download); the rest are pulled. A failed pull's message goes to containers/.
#  - Reads: a download that stops early is resumed, in this run or the next. A file is used only once it has ENA's size
#    and ENA's md5. A complete file that fails the md5 check is downloaded once more; if that fails too, both md5s are listed.
#    Several files of one kind (runs) are joined in the order listed. With HIC_PAIRS set, only the first HIC_PAIRS read
#    pairs of the first Hi-C run are streamed in; part of a file has no md5, so instead both files must have exactly that
#    many reads and end with the same read.
# The log first says whether the node can reach the internet, and ends with a list of anything it could not get.
#$ -N vg00_setup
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
mkdir -p logs reads containers busco_downloads 01_kmers 02_hifiasm 03_qc 04_omnic 05_yahs 06_tracks 07_final

JOB=${JOB_ID:-${SLURM_JOB_ID:-}}
MISSING=()
need() { MISSING+=("$1"); echo "   not done: $1"; }
online() { local c; c=$(curl -s -m 20 -o /dev/null -w '%{http_code}' "$1" 2>/dev/null || true); [ -n "$c" ] && [ "$c" != 000 ]; }

NET=; online https://quay.io/v2/ && online https://ftp.sra.ebi.ac.uk/ && NET=1
if [ -n "$JOB" ]; then where="job $JOB"; else where="login node"; fi
echo "== $(hostname) ($where): internet: ${NET:-no}"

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

echo "== reads from ENA"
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
get_reads() {  # get_reads <file> <list: URL md5 bytes, one file per line>: each checked against ENA, then joined in order
  local out=$1 url md5 bytes f ok=1 parts=()
  if [ -s "$out" ]; then echo "   $(basename "$out"): in place"; return 0; fi
  mkdir -p reads/runs
  while read -r url md5 bytes; do
    [ -n "$url" ] || continue
    f=reads/runs/$(basename "$url"); fetch_checked "$url" "$f" "$md5" "$bytes"
    if [ -s "$f" ]; then parts+=("$f"); else ok=0; fi
  done <<< "$2"
  { [ "$ok" = 1 ] && [ ${#parts[@]} -gt 0 ]; } || return 0
  if [ ${#parts[@]} -eq 1 ]; then mv "${parts[0]}" "$out"
  else cat "${parts[@]}" > "$out.part" && mv "$out.part" "$out" && rm -f "${parts[@]}"; fi
  echo "   $(basename "$out"): ${#parts[@]} ENA file(s)"
}
first_pairs() {  # first_pairs <n>: the first n read pairs of the first Hi-C run, streamed (see the header)
  local n4=$(( $1 * 4 )) i src out rows last last1= last2= ok=1
  if [ -s "$HIC1" ] && [ -s "$HIC2" ]; then echo "   Hi-C: in place"; return 0; fi
  if [ -z "$NET" ]; then need "Hi-C (first $1 pairs)"; return 0; fi
  for i in 1 2; do
    if [ "$i" = 1 ]; then src=$(awk 'NF {print $1; exit}' <<< "$HIC1_FILES"); out=$HIC1
    else src=$(awk 'NF {print $1; exit}' <<< "$HIC2_FILES"); out=$HIC2; fi
    # streamed, so a broken connection means starting again: up to 6 tries (12 Nov 2026: on 11 Nov ENA dropped the
    # V. crabro HiFi download six times, and both Hi-C streams failed at once, leaving 0 lines)
    for try in 1 2 3 4 5 6; do
      { curl -sS -f -L --speed-limit 100000 --speed-time 300 "$src" 2> "$out.curl.log" | gzip -dc 2>/dev/null \
          | head -n "$n4" | gzip -1 > "$out.part"; } || true
      read -r rows last < <(gzip -dc "$out.part" 2>/dev/null | awk 'NR % 4 == 1 {h = $1} END {print NR, h}')
      [ "$rows" = "$n4" ] && break
      echo "   $(basename "$out"): try $try stopped at $rows lines ($(grep -v '(23)' "$out.curl.log" | tail -1)); again in 1 min"
      sleep 60
    done
    rm -f "$out.curl.log"
    echo "   $(basename "$out"): $rows lines, last read $last"
    [ "$rows" = "$n4" ] || ok=0
    if [ "$i" = 1 ]; then last1=${last%/1}; else last2=${last%/2}; fi
  done
  if [ "$ok" = 1 ] && [ "$last1" = "$last2" ]; then
    mv "$HIC1.part" "$HIC1"; mv "$HIC2.part" "$HIC2"; echo "   Hi-C: the first $1 pairs"
  else need "Hi-C, first $1 pairs (line counts or last reads differ; resubmit to try again)"; fi
}
get_reads "$HIFI" "$HIFI_FILES"
if [ -n "${HIC_PAIRS:-}" ]; then first_pairs "$HIC_PAIRS"
else get_reads "$HIC1" "$HIC1_FILES"; get_reads "$HIC2" "$HIC2_FILES"; fi

echo "== BUSCO lineage"
if [ ! -d "$BUSCO_LINEAGE" ]; then
  if [ -n "$NET" ] && [ -s containers/busco.sif ]; then
    run busco busco --download_path "$BASE/busco_downloads" --download hymenoptera_odb10 || need "BUSCO lineage (download failed)"
  else need "BUSCO lineage hymenoptera_odb10"; fi
fi

echo "== old assembly (the published one, from NCBI)"
if [ ! -s 03_qc/old_assembly.fa ]; then
  fetch_checked "$OLD_URL" 03_qc/old_assembly.fa.gz "$OLD_MD5" "$OLD_BYTES"
  if [ -s 03_qc/old_assembly.fa.gz ]; then
    gzip -dc 03_qc/old_assembly.fa.gz > 03_qc/old_assembly.fa.part && mv 03_qc/old_assembly.fa.part 03_qc/old_assembly.fa && rm 03_qc/old_assembly.fa.gz
  fi
fi

ls -lh reads containers
if [ ${#MISSING[@]} -gt 0 ]; then
  echo "== NOT DONE (${#MISSING[@]}):"; printf '   %s\n' "${MISSING[@]}"
  if [ -n "$JOB" ] && [ -n "$NET" ]; then
    echo "This node reached the internet, so resubmit the job (qsub scripts/00_setup.sh): it keeps what is done and"
    echo "carries on with partial downloads. Then resubmit the steps held behind it."
  else
    echo "Get these on a login node with: bash scripts/00_setup.sh (it pulls no containers there; if containers are listed"
    echo "because this node had no internet: PULL_ON_LOGIN=1 bash scripts/00_setup.sh). Then resubmit the held steps."
  fi
  exit 1
fi
echo "Setup done."
