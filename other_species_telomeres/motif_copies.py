"""Exact copies of a telomere motif (both strands) in an assembly, all and in tandem runs of >= 3; per Mb.
Usage: python3 motif_copies.py assembly.fa MOTIF"""
import sys, gzip, re
fn, m = sys.argv[1], sys.argv[2].upper(); rc = m.translate(str.maketrans("ACGT", "TGCA"))[::-1]
op = gzip.open if fn.endswith(".gz") else open
tot = run3 = size = 0; buf = []
def count(s):
    global tot, run3, size
    s = s.upper(); size += len(s)
    for p in (m, rc):
        tot += len(re.findall(p, s))
        run3 += sum((x.end() - x.start()) // len(p) for x in re.finditer(f"(?:{p}){{3,}}", s))
with op(fn, "rt") as fh:
    for line in fh:
        if line[0] == ">":
            if buf: count("".join(buf))
            buf = []
        else: buf.append(line.strip())
if buf: count("".join(buf))
print(f"{fn.split('/')[-1]}\t{m}\tcopies {tot}\tin runs>=3 {run3}\tper Mb {tot/size*1e6:.1f}\tbp in runs {run3*len(m)/1e3:.1f} kb")
