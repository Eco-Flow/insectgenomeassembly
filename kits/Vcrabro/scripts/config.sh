# Settings shared by every step. Edit the paths in the first block, then leave the rest.
# Every job script sources this file; submit jobs from $BASE (the folder that holds scripts/).
# Vespa crabro, Darwin Tree of Life: PacBio HiFi and Arima v2 Hi-C from one female (ENA PRJEB45138, SAMEA7520572).
# The published assembly iyVesCrab1.2 (GCA_910589235.2) is the "old" assembly here.
# The L. flavolineata kit's steps and layout rules (11 Nov 2026) for one diploid wasp, without the annotation lift-over.

# ---- edit these -------------------------------------------------------------------------
BASE=$HOME/Scratch/Vcrabro_reassembly                 # this kit, copied to Myriad
ENA=https://ftp.sra.ebi.ac.uk/vol1/fastq
# Reads (HiFi 3 runs, 18.6 Gb (13.8 GB, ~81x); Hi-C 1 run of 817 M pairs (56.6 GB), of which the first 200 M are used). One file per line: URL, ENA's md5, size in bytes (from ENA, 11 Nov 2026).
HIFI_FILES="
$ENA/ERR640/004/ERR6406214/ERR6406214.fastq.gz 1db64d94f14486cacaf218da944bc59b 13356191494
$ENA/ERR660/007/ERR6608657/ERR6608657.fastq.gz da5ae79b052e3b862bdbcfb15fbd1bf2 153517694
$ENA/ERR660/008/ERR6608658/ERR6608658.fastq.gz 702cb2626724ea4355adf42be397914d 299110048
"
HIC1_FILES="
$ENA/ERR605/009/ERR6054859/ERR6054859_1.fastq.gz 33c430478380c1b4fbbb3e8e179b996b 27536204092
"
HIC2_FILES="
$ENA/ERR605/009/ERR6054859/ERR6054859_2.fastq.gz b45e443c0cc8033119dca6b40dd59309 29026956926
"
HIC_PAIRS=200000000   # only the first 200 M of the run's 817 M pairs (L. flavolineata: 164 M, for a larger genome)
OLD_URL=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/910/589/235/GCA_910589235.2_iyVesCrab1.2/GCA_910589235.2_iyVesCrab1.2_genomic.fna.gz
OLD_MD5=9dbc78e3fe584431a8adcbe6e0dd898a; OLD_BYTES=63452768   # NCBI's md5checksums.txt
SHARE_FROM="$HOME/Scratch/Bjuncea_reassembly $HOME/Scratch/Pdominula_reassembly $HOME/Scratch/Lflavolineata_reassembly"   # kits whose containers step 0 reuses
# -----------------------------------------------------------------------------------------

HIFI=$BASE/reads/Vcrabro_HiFi.fastq.gz
HIC1=$BASE/reads/Vcrabro_HiC_R1.fastq.gz
HIC2=$BASE/reads/Vcrabro_HiC_R2.fastq.gz
MITO=$BASE/reference/Vcrabro_mitogenome_OU342425.1.fasta   # the mitochondrial record of iyVesCrab1.2
BUSCO_LINEAGE=$BASE/busco_downloads/lineages/hymenoptera_odb10           # same lineage as the paper

PREFIX=vcra
NAME=Vcrabro_v2        # the final assembly (step 7)
TELO_G=TTGCGTCAGGG     # telomere repeat, G-rich strand: as in Polistes and Belonogaster; found in all four Vespa assemblies checked (V. crabro, V. velutina, two V. mandarinia)
TELO_C=CCCTGACGCAA     # same repeat, C-rich strand: the form hifiasm --telo-m expects
TAXID=7445
GENOME_SIZE=229300000  # iyVesCrab1.2: 229.3 Mb in 25 chromosomes; step 1 prints a k-mer estimate
CHR_ENDS=50             # 25 chromosomes (step 1b)
# Satellite (step 6). Rule, as in the P. dominula and L. flavolineata kits: if one period dominates
# 06_tracks/contigs.trf_periods.tsv, that period and 2-4x it, each +-3%. Not set until step 6 has run.
SAT_RANGES=
SAT_NAME=
# 16 Nov 2026: left empty, the satellites come from the rule (helpers/choose_satellite.py, run on the step 6 table)
if [ -z "$SAT_RANGES" ] && [ -s "$BASE/06_tracks/satellite_choice.sh" ]; then source "$BASE/06_tracks/satellite_choice.sh"; fi

# Contigs to scaffold (step 04 onwards): set after step 3 by the rule in the README.
CONTIGS=$BASE/02b_purged/hifiasm_primary/purged.fa

# ---- containers -------------------------------------------------------------------------
module load singularity-env 2>/dev/null || true
if command -v apptainer >/dev/null 2>&1; then CT=apptainer; else CT=singularity; fi
SIF=$BASE/containers
BIND="-B $(readlink -f $HOME/Scratch)"
[ -n "${TMPDIR:-}" ] && BIND="$BIND -B $TMPDIR"
run() {  # run <container> <command...>
  local img=$1; shift
  [ -s "$SIF/$img.sif" ] || { echo "Missing container $SIF/$img.sif (made by step 0; see its log in logs/)" >&2; return 1; }
  $CT exec $BIND "$SIF/$img.sif" "$@"
}
module load python3/recommended 2>/dev/null || true   # helpers use the standard library only
THREADS=${NSLOTS:-4}

# SGE starts a held job as soon as the job it waits for ends, whether or not that job worked. So each step begins with
# `require`: it checks the containers and input files the step uses, and if any is missing or empty it stops before
# doing anything and names the step that should have made it.
require() {  # require <container>... "<file or folder>:<step that makes it>"...
  local x f miss=0
  for x in "$@"; do
    if [[ $x == *:* ]]; then
      f=${x%:*}
      if [ ! -s "$f" ] && [ ! -d "$f" ]; then
        case ${x##*:} in step*) echo "Missing input $f (made by ${x##*:}; see its log in logs/)" >&2;;
                         *) echo "Missing input $f (${x##*:})" >&2;; esac
        miss=1
      fi
    else
      [ -s "$SIF/$x.sif" ] || { echo "Missing container $SIF/$x.sif (made by step 0; see its log in logs/)" >&2; miss=1; }
    fi
  done
  [ "$miss" -eq 0 ] || { echo "Stopped before doing anything: an earlier step has not finished, or failed." >&2; exit 1; }
}

# one line per assembly from a Merqury run: <qc name> <QV> <k-mer completeness %>
# Merqury appends to .qv and .completeness.stats when rerun in the same directory, so take the last row
mq_row() {  # mq_row <qc name> <fasta> <merqury dir> <merqury prefix>
  local b qv comp; b=$(basename "$2"); b=${b%.*}
  qv=$(awk -v b="$b" '$1==b{v=$4} END{print v}' "$3/$4.qv" 2>/dev/null)
  comp=$(awk -v b="$b" '$1==b{v=$5} END{print v}' "$3/$4.completeness.stats" 2>/dev/null)
  printf "%s\t%s\t%s\n" "$1" "${qv:-NA}" "${comp:-NA}"
}
