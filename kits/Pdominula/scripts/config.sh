# Settings shared by every step. Edit the paths in the first block, then leave the rest.
# Every job script sources this file; submit jobs from $BASE (the folder that holds scripts/).
# Polistes dominula: PacBio CLR subreads (Sequel II, November 2020) + Omni-C. The reads are not HiFi, so the contigs come
# from Flye (step 2) and the k-mer QC uses the Omni-C reads (step 1). Steps 4-6f are the B. juncea kit's.

# ---- edit these -------------------------------------------------------------------------
BASE=$HOME/Scratch/Pdominula_reassembly                     # this kit, copied to Myriad
RDSS=/rdss/rd01/ritd-ag-project-rd011y-eefav92/Polistes_dominula
CLR_RDSS=$RDSS/PacBio_FASTQ/XDOVE_20201118_S64049_PL100162253-1_B01.subreads.fastq.gz
CLR_ENA=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR387/054/SRR38761954/SRR38761954_subreads.fastq.gz   # fallback (public, same run)
CLR_ENA_MD5=1494e6d29f478cfde51c26483a78f452; CLR_ENA_BYTES=43751724879
HIC_SRR=SRR38761953                                         # Omni-C (DTG-OmniC-289), 67,904,848 pairs, as FASTQ from ENA:
HIC1_ENA=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR387/053/SRR38761953/SRR38761953_1.fastq.gz
HIC1_MD5=69e45fc1c05a6074c3ba53ff7a4370cb; HIC1_BYTES=3897687064   # ENA's md5 and file size (checked 7 Nov 2026)
HIC2_ENA=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR387/053/SRR38761953/SRR38761953_2.fastq.gz
HIC2_MD5=fe6176fd72a39812322525f210ee0248; HIC2_BYTES=4409813286
OLD_ASM=$RDSS/Juicer/P_dominulaGenome.FINAL.fasta.gz         # current assembly (wtdbg2 + HiRise + Juicer)
OLD_CTG=$RDSS/wtdbg2/purged.fa.gz                           # its contigs (Dovetail's wtdbg2, purged), compared in step 3
SHARE_FROM="$HOME/Scratch/Bjuncea_reassembly $HOME/Scratch/Lflavolineata_reassembly"   # other kits whose containers step 0 reuses
# -----------------------------------------------------------------------------------------

CLR=$BASE/reads/Pdominula_CLR_subreads.fastq.gz
CLR_SEL=$BASE/reads/Pdominula_CLR_longest.fasta            # step 2: longest subread per ZMW, longest first, to TARGET_COV
HIC1=$BASE/reads/Pdominula_OmniC_R1.fastq.gz
HIC2=$BASE/reads/Pdominula_OmniC_R2.fastq.gz
MITO=$BASE/reference/Pgallicus_mitogenome_ON017795.1.fasta  # no P. dominula mitogenome on NCBI; P. gallicus, same subgenus
OLD_GFF=$BASE/reference/Polistes_dominula_final_annot.gff   # V2 annotation used in the paper (md5 c25f14a9..., = Zenodo 23264930 V2)
BUSCO_LINEAGE=$BASE/busco_downloads/lineages/hymenoptera_odb10       # same lineage as the paper

PREFIX=pdom
TELO_G=TTGCGTCAGGG     # telomere repeat, G-rich strand (same as B. juncea; confirmed in the P. dominula reads, 6 Nov 2026)
TELO_C=CCCTGACGCAA     # C-rich strand
TAXID=743375           # Polistes dominula
GENOME_SIZE=220000000  # for read selection and Flye; the assemblies are 214-238 Mb. Step 1 prints a k-mer estimate
TARGET_COV=80          # x GENOME_SIZE of the longest reads given to Flye (the run has about 680x of subreads)
# Satellite (step 6): the top period in 06_tracks/contigs.trf_periods.tsv on 10 Nov 2026 was 169 bp (3.41 Mb in arrays
# >= 2 kb; with its variants and multiples about 8 Mb, ~3.5% of the contigs). Rule: that period and 2-4x it, each +-3%.
SAT_RANGES=164-174,328-348,492-522,656-696
SAT_NAME=sat169

# Contigs to scaffold (step 04 onwards). Default: Flye contigs after purge_dups. Change after step 03 if another set is better.
CONTIGS=$BASE/02_flye/purged.fa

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

module load python3/recommended 2>/dev/null || true   # helpers use the standard library only
THREADS=${NSLOTS:-4}

# one line per assembly from a Merqury run: <qc name> <QV> <k-mer completeness %>
# Merqury appends to .qv and .completeness.stats when rerun in the same directory, so take the last row
mq_row() {  # mq_row <qc name> <fasta> <merqury dir> <merqury prefix>
  local b qv comp; b=$(basename "$2"); b=${b%.*}
  qv=$(awk -v b="$b" '$1==b{v=$4} END{print v}' "$3/$4.qv" 2>/dev/null)
  comp=$(awk -v b="$b" '$1==b{v=$5} END{print v}' "$3/$4.completeness.stats" 2>/dev/null)
  printf "%s\t%s\t%s\n" "$1" "${qv:-NA}" "${comp:-NA}"
}
