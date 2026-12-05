import sys, gzip, re
fn = sys.argv[1]; op = gzip.open if fn.endswith(".gz") else open
L, s, buf, nseq, tot = [], None, [], 0, 0
def flush(b):
    global nseq, tot
    q = "".join(b).upper(); nseq += 1; tot += len(q)
    L.extend(len(c) for c in re.split(r"N{10,}", q) if c)
with op(fn, "rt") as fh:
    for line in fh:
        if line[0] == ">":
            if buf: flush(buf)
            buf = []
        else: buf.append(line.strip())
if buf: flush(buf)
L.sort(reverse=True); h, c = sum(L) / 2, 0
for x in L:
    c += x
    if c >= h: break
print(f"{fn.split('/')[-1]}\tsequences {nseq}\tsize {tot/1e6:.1f} Mb\tcontigs {len(L)}\tcontig N50 {x/1e3:.0f} kb\tgaps {len(L)-nseq}")
