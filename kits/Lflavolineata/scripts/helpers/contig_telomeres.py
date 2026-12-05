"""Telomere arrays in an assembly (contigs or scaffolds).
Arrays = >= 3 tandem copies of the motif (G-rich strand given) or its reverse complement, merged within 1 kb.
An end is "capped" if an array lies within 10 kb of it in telomere orientation: C-rich (reverse complement) at the
left end, G-rich at the right end. T2T = sequence capped at both ends. Internal arrays (>= 2 kb, > 10 kb from an end)
are reported with whether they touch an assembly gap (N run) - the pattern seen in the old assembly.
Usage: python3 contig_telomeres.py assembly.fa TTGCGTCAGGG [--bed arrays.bed] [--min-seq 100000]
"""
import sys, re, gzip, argparse
ap = argparse.ArgumentParser(); ap.add_argument("fasta"); ap.add_argument("motif")
ap.add_argument("--bed"); ap.add_argument("--min-seq", type=int, default=100000)
a = ap.parse_args()
m = a.motif.upper(); rc = m.translate(str.maketrans("ACGT", "TGCA"))[::-1]
pg, pc, gap = re.compile(f"(?:{m}){{3,}}"), re.compile(f"(?:{rc}){{3,}}"), re.compile(r"N{10,}")
def seqs(fn):
    op = gzip.open if fn.endswith(".gz") else open
    name, buf = None, []
    with op(fn, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name: yield name, "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else: buf.append(line.strip())
    if name: yield name, "".join(buf).upper()
n = ends = capped = wrong = t2t = internal = internal_gap = 0
bed = open(a.bed, "w") if a.bed else None
for name, s in seqs(a.fasta):
    L = len(s)
    hits = sorted([(x.start(), x.end(), "G") for x in pg.finditer(s)] + [(x.start(), x.end(), "C") for x in pc.finditer(s)])
    arr = []
    for b, e, st in hits:
        if arr and b <= arr[-1][1] + 1000: arr[-1][1] = max(arr[-1][1], e); arr[-1][2][st] += e - b
        else: arr.append([b, e, {"G": (e - b) * (st == "G"), "C": (e - b) * (st == "C")}])
    gaps = [(x.start(), x.end()) for x in gap.finditer(s)]
    left = right = False
    for b, e, d in arr:
        st = "G" if d["G"] >= d["C"] else "C"
        kind = "internal"
        if b < 10000: kind = "left_end"; left = left or st == "C"; wrong += st != "C"
        elif e > L - 10000: kind = "right_end"; right = right or st == "G"; wrong += st != "G"
        elif e - b >= 2000:
            internal += 1 if L >= a.min_seq else 0
            if any(g0 - 1500 <= e and b <= g1 + 1500 for g0, g1 in gaps): internal_gap += 1 if L >= a.min_seq else 0; kind = "internal_at_gap"
        if bed: bed.write(f"{name}\t{b}\t{e}\t{kind}\t{e-b}\t{'+' if st == 'G' else '-'}\n")
    if L >= a.min_seq:
        n += 1; ends += 2; capped += left + right; t2t += left and right
print(f"{a.fasta}\tsequences>={a.min_seq//1000}kb\t{n}\tends\t{ends}\tends_capped\t{capped}\tT2T\t{t2t}"
      f"\twrong_orientation_end_arrays\t{wrong}\tinternal_arrays>=2kb\t{internal}\tinternal_at_gap\t{internal_gap}")
