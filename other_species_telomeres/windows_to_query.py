"""Map 50 kb windows from the target (lab) assembly to another assembly, to see which target positions the other assembly
puts next to each other. Windows: both ends of every target sequence >= 2 Mb, plus both sides of each breakpoint given.
Usage: python windows_to_query.py target.fa other.fa label [seq:pos ...]"""
import sys, gzip, re
import mappy as mp
tfa, ofa, label, bps = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
W = 50000
def seqs(fn):
    op = gzip.open if fn.endswith(".gz") else open
    name, buf = None, []
    with op(fn, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name: yield name, "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else: buf.append(line.strip())
    if name: yield name, "".join(buf).upper()
T = {n: s for n, s in seqs(tfa) if len(s) >= 2000000}
wins = []
for n, s in T.items():
    wins += [(n, "start", 0, W), (n, "end", len(s) - W, len(s))]
for bp in bps:
    n, p = bp.split(":"); p = int(p)
    wins += [(n, f"{p//1000}kb-left", p - W - 20000, p - 20000), (n, f"{p//1000}kb-right", p + 20000, p + W + 20000)]
al = mp.Aligner(ofa, preset="asm20")
OL = {n: len(s) for n, s in seqs(ofa)}
for n, tag, b, e in wins:
    q = T[n][b:e].replace("N", "")
    hits = [h for h in al.map(q) if h.is_primary and h.mapq >= 20]
    if not hits: print(label, n, tag, b, e, "unmapped", sep="\t"); continue
    h = max(hits, key=lambda h: h.q_en - h.q_st)
    print(label, n, tag, b, e, h.ctg, OL[h.ctg], h.r_st, h.r_en, "+" if h.strand == 1 else "-", h.q_en - h.q_st, sep="\t")
