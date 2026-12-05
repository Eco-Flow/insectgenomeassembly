"""Gap (N run >= 10) size counts in an assembly, and the size of the nearest gap to each internal_at_gap array.
Usage: python gap_sizes.py asm.fa [arrays.bed]"""
import sys, gzip, re, collections
fn = sys.argv[1]; op = gzip.open if fn.endswith(".gz") else open
want = collections.defaultdict(list)
if len(sys.argv) > 2:
    for l in open(sys.argv[2]):
        f = l.split()
        if f[3] == "internal_at_gap": want[f[0]].append((int(f[1]), int(f[2])))
allc, atc = collections.Counter(), collections.Counter()
def do(n, s):
    g = [(m.start(), m.end()) for m in re.finditer(r"[Nn]{10,}", s)]
    allc.update(e - b for b, e in g)
    for b, e in want.get(n, []):
        g0, g1 = min(g, key=lambda x: min(abs(x[0] - e), abs(b - x[1])))
        atc[g1 - g0] += 1
name, buf = None, []
with op(fn, "rt") as fh:
    for line in fh:
        if line[0] == ">":
            if name: do(name, "".join(buf))
            name, buf = line[1:].split()[0], []
        else: buf.append(line.strip())
do(name, "".join(buf))
print(fn.split("/")[-1], "| all gaps:", dict(allc.most_common(4)), "| at telomere arrays:", dict(atc))
