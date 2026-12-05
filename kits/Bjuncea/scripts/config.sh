# Settings shared by every step. Edit the paths in the first block, then leave the rest.
# Every job script sources this file; submit jobs from $BASE (the folder that holds scripts/).

# ---- edit these -------------------------------------------------------------------------
BASE=$HOME/Scratch/Bjuncea_reassembly                     # this kit, copied to Myriad
HIFI_RDSS=/rdss/rd01/ritd-ag-project-rd014j-eefav92/Belonogaster_juncea/PacBio_FASTQ/DTG-DNA-1074.r64296e222347B01.subreads_ccs.fastq.gz
HIFI_ENA=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/068/SRR39278268/SRR39278268_subreads.fastq.gz   # fallback (public, same 1.73 M reads)
OLD_ASM=$HOME/Scratch/input/B_juncea/B_junceaGenome.FINAL.fasta.gz                 # current assembly (GCA_057814355.1)
OLD_GFF=$HOME/Scratch/rnaseq_belono/Belonogaster_juncea_final_annot.gff           # V2 annotation used in the paper
# -----------------------------------------------------------------------------------------

HIFI=$BASE/reads/Bjuncea_HiFi.fastq.gz
HIC1=$BASE/reads/Bjuncea_OmniC_R1.fastq.gz
HIC2=$BASE/reads/Bjuncea_OmniC_R2.fastq.gz
SAT=$BASE/reference/satellite_296bp_consensus.fa
MITO=$BASE/reference/Bjuncea_mitogenome.fasta
BUSCO_LINEAGE=$BASE/busco_downloads/lineages/hymenoptera_odb10       # same lineage as the paper

PREFIX=bjun
TELO_G=TTGCGTCAGGG     # telomere repeat, G-rich strand (Fajkus et al. 2023; confirmed in B. juncea)
TELO_C=CCCTGACGCAA     # same repeat, C-rich strand: the form hifiasm --telo-m expects (cf. CCCTAA for human)
TAXID=91396            # Belonogaster juncea

# Contigs to scaffold (step 04 onwards). Default: Hi-C-phased haplotype 1. Change after step 03 if another set is better.
CONTIGS=$BASE/02_hifiasm/$PREFIX.hic.hap1.p_ctg.fa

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
