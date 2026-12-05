# Settings shared by every step. Edit the paths in the first block, then leave the rest.
# Every job script sources this file; submit jobs from $BASE (the folder that holds scripts/).
# Liostenogaster flavolineata: PacBio HiFi (Sequel II, June 2022) + Omni-C, both public on ENA (BioProject PRJNA1415745).
# The B. juncea kit's steps, with L. flavolineata's own satellite (308 bp, found in step 6) in place of the 296-bp one.

# ---- edit these -------------------------------------------------------------------------
BASE=$HOME/Scratch/Lflavolineata_reassembly                 # this kit, copied to Myriad
ENA=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392
HIFI_ENA=$ENA/004/SRR39261604/SRR39261604_subreads.fastq.gz  # HiFi, 1,238,142 reads, 18.3 Gb (13.7 GB)
HIFI_MD5=fb22f4b931696c2c9304338048d1f01b; HIFI_BYTES=13692417929   # ENA's md5 and file size (checked 7 Nov 2026)
HIC1_ENA=$ENA/003/SRR39261603/SRR39261603_1.fastq.gz         # Omni-C (DTG-OmniC-463), 164,349,238 pairs
HIC1_MD5=7fee051fab3b87b4cb0ad81bee6ada82; HIC1_BYTES=13003633439
HIC2_ENA=$ENA/003/SRR39261603/SRR39261603_2.fastq.gz
HIC2_MD5=6cf57dc3ef942939f9016ad07ebdd45d; HIC2_BYTES=14460747014
OLD_ASM=$HOME/Scratch/GOTITS_synteny/synteny_belonogaster_paper/dataforbelono/SoftmaskedL_flavolineata_Dovetail.FINAL.fasta.gz   # the assembly used in the paper
SHARE_FROM="$HOME/Scratch/Bjuncea_reassembly $HOME/Scratch/Pdominula_reassembly"   # other kits whose containers step 0 reuses
# -----------------------------------------------------------------------------------------

HIFI=$BASE/reads/Lflavolineata_HiFi.fastq.gz
HIC1=$BASE/reads/Lflavolineata_OmniC_R1.fastq.gz
HIC2=$BASE/reads/Lflavolineata_OmniC_R2.fastq.gz
MITO=$BASE/reference/Lflavolineata_mitogenome_from_old_assembly.fasta   # one copy of the mitochondrial contig in old chr 1
OLD_GFF=$BASE/reference/Liostenogaster_flavolineata_final_annot.gff     # V2 annotation used in the paper (= Zenodo 23266517 V2)
BUSCO_LINEAGE=$BASE/busco_downloads/lineages/hymenoptera_odb10           # same lineage as the paper

PREFIX=lfla
TELO_G=TTCGGTCTGGG     # telomere repeat, G-rich strand (L. flavolineata; differs from Belonogaster/Polistes TTGCGTCAGGG)
TELO_C=CCCAGACCGAA     # same repeat, C-rich strand: the form hifiasm --telo-m expects
TAXID=85445            # Liostenogaster flavolineata
GENOME_SIZE=370000000  # the old assembly is 370 Mb in 13 chromosomes; step 1 prints a k-mer estimate
# Satellite (step 6). Rule, as in the P. dominula kit: if one period dominates 06_tracks/contigs.trf_periods.tsv, that
# period and 2-4x it, each +-3%. Result 11 Nov 2026: 308 bp, 885 arrays >= 2 kb, 47.6 Mb at 308 alone (the next family,
# 108 bp, 4.7 Mb), with 616, 924 and 1232 bp among the next periods.
SAT_RANGES=299-317,598-634,896-952,1195-1269
SAT_NAME=sat308

# Contigs to scaffold (step 04 onwards). Chosen 10 Nov 2026 by the step 3 rule (README): hifiasm HiFi-only primary,
# purged with depth cut-offs from the read k-mers (step 2b). The reads come from several wasps, so hap1 is not used.
CONTIGS=$BASE/02b_purged/hifiasm_primary_kmercut/purged.fa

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
