# Settings shared by every step. Edit the paths in the first block, then leave the rest.
# Every job script sources this file; submit jobs from $BASE (the folder that holds scripts/).
# Vespula germanica, Darwin Tree of Life: PacBio HiFi and Arima v2 Hi-C from one female (ENA PRJEB43736, SAMEA7520575).
# The published assembly iyVesGerm1.1 (GCA_905340365.1) is the "old" assembly here.
# The L. flavolineata kit's steps and layout rules (11 Nov 2026) for one diploid wasp, without the annotation lift-over.

# ---- edit these -------------------------------------------------------------------------
BASE=$HOME/Scratch/Vgermanica_reassembly                 # this kit, copied to Myriad
ENA=https://ftp.sra.ebi.ac.uk/vol1/fastq
# Reads (HiFi 1 run, 14.9 Gb (10.6 GB, ~72x); Hi-C 3 runs, 184.7 M pairs (18.0 GB)). One file per line: URL, ENA's md5, size in bytes (from ENA, 11 Nov 2026).
HIFI_FILES="
$ENA/ERR663/006/ERR6635596/ERR6635596.fastq.gz 1b5f6218c50a07b009cad8fa2ec593ae 10553474661
"
HIC1_FILES="
$ENA/ERR605/002/ERR6054562/ERR6054562_1.fastq.gz e7d13f58e9726413b892bbd2d4469bf9 2986929339
$ENA/ERR605/003/ERR6054563/ERR6054563_1.fastq.gz 26cb4f737cbfc7e0ee6ea6915a797a58 2929174640
$ENA/ERR605/004/ERR6054564/ERR6054564_1.fastq.gz 22477e24af2fe3d3514839be1aca40f0 2901398560
"
HIC2_FILES="
$ENA/ERR605/002/ERR6054562/ERR6054562_2.fastq.gz 734056321976f3d1c0287daf0ea66964 3095146246
$ENA/ERR605/003/ERR6054563/ERR6054563_2.fastq.gz b046fc0289e523bba6dd0a3c4ea3d44b 3058097517
$ENA/ERR605/004/ERR6054564/ERR6054564_2.fastq.gz 968203db907890c5a5cdca82c4f24feb 3031089537
"
HIC_PAIRS=                   # empty: every pair
OLD_URL=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/905/340/365/GCA_905340365.1_iyVesGerm1.1/GCA_905340365.1_iyVesGerm1.1_genomic.fna.gz
OLD_MD5=71c7c49283dbd7c19aa4a8f7786d1724; OLD_BYTES=59139269   # NCBI's md5checksums.txt
SHARE_FROM="$HOME/Scratch/Bjuncea_reassembly $HOME/Scratch/Pdominula_reassembly $HOME/Scratch/Lflavolineata_reassembly"   # kits whose containers step 0 reuses
# -----------------------------------------------------------------------------------------

HIFI=$BASE/reads/Vgermanica_HiFi.fastq.gz
HIC1=$BASE/reads/Vgermanica_HiC_R1.fastq.gz
HIC2=$BASE/reads/Vgermanica_HiC_R2.fastq.gz
MITO=$BASE/reference/Vgermanica_mitogenome_HG996553.1.fasta   # the mitochondrial record of iyVesGerm1.1
BUSCO_LINEAGE=$BASE/busco_downloads/lineages/hymenoptera_odb10           # same lineage as the paper

PREFIX=vger
NAME=Vgermanica_v2        # the final assembly (step 7)
TELO_G=TTGCGTCTGGG     # telomere repeat, G-rich strand: found at 24 of the 50 chromosome ends of iyVesGerm1.1 (also Vespula vulgaris and Dolichovespula); one base from Vespa/Polistes TTGCGTCAGGG
TELO_C=CCCAGACGCAA     # same repeat, C-rich strand: the form hifiasm --telo-m expects
TAXID=30212
GENOME_SIZE=205800000  # iyVesGerm1.1: 205.8 Mb in 25 chromosomes; step 1 prints a k-mer estimate
CHR_ENDS=50             # 25 chromosomes (step 1b)
# Satellite (step 6). Rule, as in the P. dominula and L. flavolineata kits: if one period dominates
# 06_tracks/contigs.trf_periods.tsv, that period and 2-4x it, each +-3%. Not set until step 6 has run.
SAT_RANGES=160-170,320-340,480-510,640-680
SAT_NAME=sat165

# Contigs to scaffold (step 04 onwards): set after step 3 by the rule in the README.
# 12 Nov 2026, from 03_qc/qc_summary.tsv: hifiasm_purged is the only candidate with duplicated BUSCOs at the old
# assembly's level (D 0.2%; hap1 and the HiFi-only primary 0.3%), it is the nearest of them to the k-mer size (210.3 Mb
# against 201.3; hap1 213.8, primary 212.5), and it has the highest QV (66.5; old 51.4). 44 contigs, N50 8.22 Mb,
# 43 of 78 contig ends capped, 12 contigs telomere to telomere. Step 3b: one diploid wasp (75% of variable sites at
# minor-allele fractions 0.35-0.5).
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
