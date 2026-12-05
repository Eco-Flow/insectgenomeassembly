"""Tandem repeat unit at the ends of sequences >= 1 Mb: per end (first/last 5 kb), the period 2-30 with the highest
self-identity; if >= 0.8, the unit = most common p-mer, reported as its lexicographically smallest rotation of either strand."""
import sys, gzip, collections
fn = sys.argv[1]; W = 5000
rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
def canon(u): return min(min(x[i:] + x[:i] for i in range(len(x))) for x in (u, rc(u)))
seqs, name, buf = {}, None, []
with gzip.open(fn, "rt") as fh:
    for l in fh:
        if l[0] == ">":
            if name and sum(map(len, buf)) >= 1e6: s = "".join(buf).upper(); seqs[name] = (s[:W], s[-W:])
            name, buf = l[1:].split()[0], []
        else: buf.append(l.strip())
if name and sum(map(len, buf)) >= 1e6: s = "".join(buf).upper(); seqs[name] = (s[:W], s[-W:])
units = collections.Counter(); n = 0
for nm, ends in seqs.items():
    for w in ends:
        n += 1
        best = max(range(2, 31), key=lambda p: sum(w[i] == w[i + p] for i in range(len(w) - p)) / (len(w) - p))
        idn = sum(w[i] == w[best + i] for i in range(len(w) - best)) / (len(w) - best)
        if idn >= 0.8:
            pm = collections.Counter(w[i:i + best] for i in range(len(w) - best))
            units[canon(pm.most_common(1)[0][0])] += 1
print(fn.split("/")[-1][:40], f"ends {n}", " ".join(f"{u}:{k}" for u, k in units.most_common(4)), sep="\t")
