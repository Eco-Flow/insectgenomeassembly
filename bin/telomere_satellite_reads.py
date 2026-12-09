#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Read-level test: are telomere arrays (TTGCGTCAGGG) ever physically next to the 296-bp satellite in B. juncea?

Scans HiFi reads (FASTQ or FASTA, gzipped or not). Standard library only.
For each read with >= 3 tandem telomere copies, records:
  - telomere bp and strand (G = points right, C = points left), whether the array reaches a read end;
  - 296-bp satellite content (12-mers of the consensus monomer, both strands) on each side of the telomere,
    split into the side the telomere points to ("distal", i.e. beyond the chromosome end) and the other side
    ("proximal", i.e. subtelomeric);
  - non-telomeric, non-satellite sequence on both sides (>= 2 kb each): candidate genuine interstitial telomeres;
  - head-to-head junctions (a G-rich array followed by a C-rich array in the same read): what a real end-to-end
    chromosome fusion looks like. The assembly has 9 such G | gap | C sites at scaffold joins. If the 1 kb flanks either
    side are reverse complements of each other, the read is flagged as a likely PacBio palindrome (missing-adapter) artefact.

If telomeres and satellite are never adjacent in the genome, almost no reads will carry both.
If the assembly's telomere-satellite junctions were real, many reads would span them.

Outputs:
  <prefix>.summary.txt   counts, plus total telomere bp and mean telomere length per chromosome end
  <prefix>.reads.tsv     one line per telomeric read
  <prefix>.telo_reads.fa telomeric reads, for mapping to the assembly (minimap2 -x map-hifi) to see where they anchor

Usage:
  python3 telomere_satellite_reads.py reads.fastq.gz satellite_296bp_consensus.fa out_prefix \
      [--genome-size 315800000] [--ends 78] [--motif TTGCGTCAGGG]
Other species: --motif gives their telomere repeat (G-rich strand); "none" in place of the satellite FASTA skips the
satellite columns (they read 0).
"""
import sys, gzip, re, argparse

ap = argparse.ArgumentParser()
ap.add_argument("reads"); ap.add_argument("satellite"); ap.add_argument("prefix")
ap.add_argument("--genome-size", type=float, default=315.8e6)
ap.add_argument("--ends", type=int, default=78, help="chromosome ends per haploid genome (2 x chromosomes)")
ap.add_argument("--k", type=int, default=12)
ap.add_argument("--motif", default="TTGCGTCAGGG", help="telomere repeat, G-rich strand")
a = ap.parse_args()

MOTIF = a.motif.upper()
comp = str.maketrans("ACGTN", "TGCAN")
RC = MOTIF.translate(comp)[::-1]
pg, pc = re.compile(f"(?:{MOTIF}){{3,}}"), re.compile(f"(?:{RC}){{3,}}")
pre_g, pre_c = MOTIF * 2, RC * 2

mono = "" if a.satellite == "none" else "".join(l.strip() for l in open(a.satellite) if not l.startswith(">")).upper()
circ = mono + mono[:a.k - 1]
satk = {circ[i:i + a.k] for i in range(len(mono))}
satk |= {x.translate(comp)[::-1] for x in satk}

def records(fn):
    op = gzip.open if fn.endswith(".gz") else open
    with op(fn, "rt") as fh:
        first = fh.readline()
        if first.startswith("@"):
            line = first
            while line:
                name = line[1:].split()[0]; seq = fh.readline().strip(); fh.readline(); fh.readline()
                yield name, seq.upper()
                line = fh.readline()
        else:
            name, buf = first[1:].split()[0], []
            for line in fh:
                if line.startswith(">"):
                    yield name, "".join(buf).upper(); name, buf = line[1:].split()[0], []
                else: buf.append(line.strip())
            yield name, "".join(buf).upper()

def sat_bp(s):
    """approximate satellite bp: positions covered by satellite 12-mers"""
    cov = bytearray(len(s))
    for i in range(len(s) - a.k + 1):
        if s[i:i + a.k] in satk:
            cov[i:i + a.k] = b"\x01" * a.k
    return sum(cov)

n_reads = total_bp = 0
tel_reads = tel_bp_all = 0
c = {"head-to-head junction (G then C), distinct flanks": 0, "head-to-head junction, palindromic read (artefact?)": 0,
     "telomere only": 0, "satellite distal (beyond end)": 0, "satellite proximal (subtelomeric)": 0,
     "satellite both sides": 0, "interstitial candidate (>=2 kb non-telomeric on both sides)": 0,
     "array reaches a read end": 0}
out = open(a.prefix + ".reads.tsv", "w"); fa = open(a.prefix + ".telo_reads.fa", "w")
out.write("read\tlength\ttelomere_bp\tstrand\tleft_flank\tright_flank\tsat_bp_left\tsat_bp_right\tclass\n")
for name, s in records(a.reads):
    n_reads += 1; total_bp += len(s)
    if pre_g not in s and pre_c not in s:
        continue
    hits = [(m.start(), m.end(), "G") for m in pg.finditer(s)] + [(m.start(), m.end(), "C") for m in pc.finditer(s)]
    if not hits:
        continue
    g = sum(e - b for b, e, st in hits if st == "G"); cc = sum(e - b for b, e, st in hits if st == "C")
    tb = g + cc
    tel_reads += 1; tel_bp_all += tb
    st = "G" if g >= cc else "C"
    lo, hi = min(h[0] for h in hits), max(h[1] for h in hits)
    left, right = s[:lo], s[hi:]
    sl, sr = sat_bp(left), sat_bp(right)
    distal, proximal = (sr, sl) if st == "G" else (sl, sr)
    if lo < 200 or len(s) - hi < 200:
        c["array reaches a read end"] += 1
    gb = [h for h in hits if h[2] == "G"]; cb = [h for h in hits if h[2] == "C"]
    h2h = None
    if g >= 500 and cc >= 500 and max(e for b, e, _ in gb) <= min(b for b, e, _ in cb) + 50:
        lf, rf = s[max(0, lo - 1000):lo], s[hi:hi + 1000]
        if len(lf) >= 500 and len(rf) >= 500:
            km = lambda x: {x[i:i + 15] for i in range(len(x) - 14)}
            a_, b_ = km(lf), km(rf.translate(comp)[::-1])
            h2h = "palindromic" if len(a_ & b_) > 0.5 * min(len(a_), len(b_)) else "distinct"
        else:
            h2h = "distinct"
    if h2h == "distinct": cls = "head-to-head junction (G then C), distinct flanks"
    elif h2h == "palindromic": cls = "head-to-head junction, palindromic read (artefact?)"
    elif distal >= 500 and proximal >= 500: cls = "satellite both sides"
    elif distal >= 500: cls = "satellite distal (beyond end)"
    elif proximal >= 500: cls = "satellite proximal (subtelomeric)"
    elif len(left) - sl >= 2000 and len(right) - sr >= 2000: cls = "interstitial candidate (>=2 kb non-telomeric on both sides)"
    else: cls = "telomere only"
    c[cls] += 1
    out.write(f"{name}\t{len(s)}\t{tb}\t{st}\t{len(left)}\t{len(right)}\t{sl}\t{sr}\t{cls}\n")
    fa.write(f">{name} telomere_bp={tb} strand={st} class={cls.replace(' ', '_')}\n{s}\n")
out.close(); fa.close()

cov = total_bp / a.genome_size
with open(a.prefix + ".summary.txt", "w") as fh:
    def p(x): print(x); fh.write(x + "\n")
    p(f"reads: {n_reads}  bases: {total_bp/1e9:.2f} Gb  coverage: {cov:.1f}x (genome size {a.genome_size/1e6:.1f} Mb)")
    p(f"reads with >= 3 tandem {MOTIF}: {tel_reads}")
    for k, v in c.items(): p(f"  {k}: {v}")
    if cov > 0:
        per_genome = tel_bp_all / cov
        p(f"telomeric bp per haploid genome: {per_genome/1e3:.0f} kb; mean per chromosome end ({a.ends} ends): {per_genome/a.ends/1e3:.1f} kb")
