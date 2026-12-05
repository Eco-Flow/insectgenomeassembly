"""Where do another assembly's telomere-capped ends land in a target assembly that lacks telomere arrays?
For each capped end (contig_telomeres.py bed: left_end '-' or right_end '+', on sequences >= --min-seq), the --flank bp
next to the array are mapped to the target (mappy, asm20). The point where the telomere would start is projected onto
the target, with the direction it would point. Class: 'end' if the target sequence ends within --near bp in that
direction; 'gap' if instead an N run lies within --near bp (a telomere-capped end joined to something at a gap);
'inside' if the target continues past it without a gap; 'unmapped' if no hit with MAPQ >= 20 covers >= 50% of the flank.
Usage: python telomere_flanks_to_target.py target.fa query.fa query.arrays.bed label [--flank 50000] [--near 100000]"""
import sys, gzip, re, argparse
import mappy as mp
ap = argparse.ArgumentParser()
ap.add_argument("target"); ap.add_argument("query"); ap.add_argument("bed"); ap.add_argument("label")
ap.add_argument("--flank", type=int, default=50000); ap.add_argument("--near", type=int, default=100000)
ap.add_argument("--min-seq", type=int, default=100000)
a = ap.parse_args()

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

TL, TG = {}, {}
for n, s in seqs(a.target):
    TL[n] = len(s); TG[n] = [(m.start(), m.end()) for m in re.finditer(r"N{10,}", s)]
al = mp.Aligner(a.target, preset="asm20")

caps = {}
for l in open(a.bed):
    c, b, e, kind, ln, st = l.split()
    if (kind, st) in (("left_end", "-"), ("right_end", "+")):
        caps.setdefault(c, []).append((kind, int(b), int(e)))
for n, s in seqs(a.query):
    if n not in caps or len(s) < a.min_seq: continue
    for kind, b, e in caps[n]:
        q = s[e:e + a.flank] if kind == "left_end" else s[max(0, b - a.flank):b]
        hits = [h for h in al.map(q) if h.is_primary and h.mapq >= 20]
        if not hits or max(h.q_en - h.q_st for h in hits) < 0.5 * len(q):
            print(a.label, n, len(s), kind, "unmapped", ".", ".", ".", ".", ".", sep="\t"); continue
        h = max(hits, key=lambda h: h.q_en - h.q_st)
        # project the telomere-side end of the flank onto the target, and the direction the telomere points
        if kind == "left_end":
            pos, d = (h.r_st - h.q_st, -1) if h.strand == 1 else (h.r_en + h.q_st, 1)
        else:
            tail = len(q) - h.q_en
            pos, d = (h.r_en + tail, 1) if h.strand == 1 else (h.r_st - tail, -1)
        L = TL[h.ctg]
        d_end = pos if d == -1 else L - pos
        gaps = [pos - g1 for g0, g1 in TG[h.ctg] if g1 <= pos + 1000] if d == -1 else [g0 - pos for g0, g1 in TG[h.ctg] if g0 >= pos - 1000]
        d_gap = min(gaps) if gaps else None
        cls = "end" if d_end <= a.near else "gap" if d_gap is not None and d_gap <= a.near else "inside"
        print(a.label, n, len(s), kind, cls, h.ctg, L, pos, "left" if d == -1 else "right",
              f"{d_end}" if cls == "end" else f"{d_gap}" if cls == "gap" else f"{d_end}", sep="\t")
