"""Contact between every two chromosomes of the final layout, from the 250-kb juicer dump.
O/E = contacts between A and B / expected from their trans totals (E = T_A * T_B / (sum of all trans contacts)), the
usual trans normalisation: unrelated chromosomes give about 1. Also the density between A and B as a share of A's own
density at >= 2 Mb separation, i.e. how close to 'one chromosome' the pair looks.
Usage: trans_scan.py dump.txt.gz curated_JBAT.assembly layout.chr.tsv [--top 12]"""
import sys, gzip, argparse, collections
ap = argparse.ArgumentParser(); ap.add_argument("dump"); ap.add_argument("assembly"); ap.add_argument("layout")
ap.add_argument("--top", type=int, default=12); ap.add_argument("--bin", type=int, default=250000)
a = ap.parse_args()
size, lines = {}, []
for l in open(a.assembly):
    if l.startswith(">"): f = l[1:].split(); size[int(f[1])] = int(f[2])
    elif l.strip(): lines.append([abs(int(x)) for x in l.split()])
rows = [l.rstrip("\n").split("\t") for l in open(a.layout)][1:]
x, owner = 0, []
for ln, r in zip(lines, rows):
    n = sum(size[i] for i in ln)
    name, role = r[1], r[2]
    chrom = name.split("_unloc")[0] if role in ("chrom", "unloc") else None
    owner.append((x, x + n, chrom)); x += n
nb = x // a.bin + 1
binchr = [None] * nb
for s, e, c in owner:
    if c is None: continue
    for b in range(s // a.bin, (e - 1) // a.bin + 1):
        # a bin is given to a chromosome only if it lies wholly inside it
        if b * a.bin >= s and (b + 1) * a.bin <= e: binchr[b] = c
trans = collections.Counter(); T = collections.Counter(); far = collections.Counter(); farbins = collections.Counter()
nbins = collections.Counter(c for c in binchr if c)
for l in gzip.open(a.dump, "rt"):
    i, j, v = l.split(); i, j = int(i) // a.bin, int(j) // a.bin; v = float(v)
    ci, cj = binchr[i], binchr[j]
    if ci is None or cj is None: continue
    if ci != cj:
        k = tuple(sorted((ci, cj))); trans[k] += v; T[ci] += v; T[cj] += v
    elif abs(i - j) >= 8:
        far[ci] += v
for c, n in nbins.items():
    farbins[c] = sum(max(0, n - d) for d in range(8, n))   # bin pairs >= 2 Mb apart
tot = sum(trans.values())
res = []
for (p, q), v in trans.items():
    e = T[p] * T[q] / (2 * tot) if tot else 0
    dens = v / (nbins[p] * nbins[q])
    own = min(far[p] / farbins[p] if farbins[p] else float("nan"), far[q] / farbins[q] if farbins[q] else float("nan"))
    res.append((v / e if e else 0, p, q, v, dens / own if own == own and own else float("nan")))
res.sort(reverse=True)
oe = sorted(r[0] for r in res); med = oe[len(oe) // 2]
print(f"chromosome pairs: {len(res)}; median O/E {med:.2f}; pairs with O/E >= 2: {sum(r[0] >= 2 for r in res)}; >= 3: {sum(r[0] >= 3 for r in res)}")
print("A\tB\tO/E\tcontacts\tdensity as share of own >=2 Mb density")
for oe_, p, q, v, sh in res[:a.top]:
    print(f"{p}\t{q}\t{oe_:.2f}\t{v:.0f}\t{sh:.2f}")
