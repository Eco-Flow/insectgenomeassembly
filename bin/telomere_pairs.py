#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Hi-C test of joins between telomere-capped contig ends: fusion (the two ends adjacent, with internal telomere arrays)
or the two pieces related some other way (e.g. a chromosome folded so that its arms lie side by side).
For each pair, all four end orientations are fitted with obs(s) = h x P(s + g), where P is the genome's intra-contig
contact curve and s the distance implied by the join:
  h  share of the expected contact: about 1 = joined on both homologues, about 0.5 = joined on one (heterozygous)
  g  unassembled sequence at the junction (kb), e.g. a long telomere array or satellite
  balance  contact along |d1 - d2| < 0.5 Mb over contact with |d1 - d2| >= 1 Mb (s = 1-3 Mb), each against P.
           About 1 for a direct join; far from 1 when arms lie side by side.
A direct join between the capped ends: that orientation fits best (largest h at small g) and balance is about 1.
Reference rows: uncapped joins called linked by junction_test.py, to show what h and g look like for known adjacency.
Usage: python3 telomere_pairs.py mapped.pairs.gz contigs.genome junctions.tsv [--prefix telomere_pairs]
Output: <prefix>.tsv
"""
import gzip, argparse, collections, statistics, math
from array import array
ap = argparse.ArgumentParser(); ap.add_argument("pairs"); ap.add_argument("lengths"); ap.add_argument("junctions")
ap.add_argument("--prefix", default="telomere_pairs"); ap.add_argument("--refs", type=int, default=20)
a = ap.parse_args()
K = 1000
length = {l.split()[0]: int(l.split()[1]) for l in open(a.lengths) if l.strip()}
cases = []                                           # (kind, contig a, contig b)
refs = 0
for l in open(a.junctions):
    f = l.rstrip("\n").split("\t")
    if f[0] != "join" or f[2] not in length or f[4] not in length: continue
    if f[1] == "mutual_best" and f[10] == "True" and f[11] == "True" and f[14] != "not linked": cases.append(("capped", f[2], f[3], f[4], f[5]))
    elif f[1] in ("yahs_join", "mutual_best") and f[10] == "False" and f[11] == "False" and f[14] == "linked" and refs < a.refs:
        cases.append(("reference", f[2], f[3], f[4], f[5])); refs += 1
want = {tuple(sorted((c[1], c[3]))) for c in cases}
curve = {c for c in length if length[c] >= 1000000}
intra, T = collections.Counter(), collections.Counter()
pos_intra = collections.defaultdict(lambda: array("i")); pos_join = collections.defaultdict(lambda: array("i"))
op = gzip.open if a.pairs.endswith(".gz") else open
ix = (1, 2, 3, 4, 7)
with op(a.pairs, "rt") as fh:
    for line in fh:
        if line[0] == "#":
            if line.startswith("#columns:"):
                cols = line.split()[1:]; ix = tuple(cols.index(x) for x in ("chrom1", "pos1", "chrom2", "pos2", "pair_type"))
            continue
        f = line.rstrip("\n").split("\t")
        if f[ix[4]] not in ("UU", "UR", "RU"): continue
        c1, c2 = f[ix[0]], f[ix[2]]
        if c1 not in length or c2 not in length: continue
        p1, p2 = int(f[ix[1]]), int(f[ix[3]])
        if c1 == c2:
            intra[c1] += 1
            if c1 in curve: pos_intra[c1].extend((p1, p2))
        else:
            T[c1] += 1; T[c2] += 1
            if c1 > c2: c1, c2, p1, p2 = c2, c1, p2, p1
            if (c1, c2) in want: pos_join[(c1, c2)].extend((p1, p2))
rate = {c: (2 * intra[c] + T[c]) / length[c] for c in length}
med = statistics.median(rate[c] for c in curve)
fac = {c: rate[c] / med for c in length}
edges = [0, 10, 20, 50, 100, 200, 500, 1000, 2000, 3000, 4000, 5000]
SMAX = edges[-1]
obs_s, opp_s = [0] * SMAX, [0.0] * SMAX
for c in curve:
    if fac[c] < 0.5: continue
    p = pos_intra[c]; Lk = length[c] // K
    for i in range(0, len(p), 2):
        s = abs(p[i + 1] - p[i]) // K
        if s < SMAX: obs_s[s] += 1
    for s in range(min(SMAX, Lk)): opp_s[s] += (Lk - s) * fac[c] ** 2
dens = [0.0] * SMAX
for b0, b1 in zip(edges, edges[1:]):
    o, n = sum(obs_s[b0:b1]), sum(opp_s[b0:b1])
    for s in range(b0, b1): dens[s] = o / n if n else 0.0
def span(lo, hi, s0, s1):                             # integer d1 in [lo, hi] intersected with [s0, s1]
    return max(0, min(hi, s1) - max(lo, s0) + 1)
GAPS = [0, 10, 20, 50, 100, 200, 500, 1000, 2000]
def fit(c1, e1, c2, e2):
    la, lb, fa, fb = length[c1] // K, length[c2] // K, fac[c1], fac[c2]
    key = tuple(sorted((c1, c2))); p = pos_join[key]; flip = key[0] != c1
    obs = [0] * 3000; al = of = 0
    for i in range(0, len(p), 2):
        q1, q2 = (p[i + 1], p[i]) if flip else (p[i], p[i + 1])
        d1 = ((q1 - 1) if e1 == "L" else (length[c1] - q1)) // K
        d2 = ((q2 - 1) if e2 == "L" else (length[c2] - q2)) // K
        s = d1 + d2
        if s < 3000: obs[s] += 1
        if 1000 <= s < 3000:
            if abs(d1 - d2) < 500: al += 1
            elif abs(d1 - d2) >= 1000: of += 1
    npair = [span(max(0, s - lb + 1), min(s, la - 1), 0, s) for s in range(3000)]
    best = None
    for g in GAPS:
        e = [dens[s + g] * npair[s] * fa * fb if s + g < SMAX else 0.0 for s in range(3000)]
        O, E = sum(obs[10:]), sum(e[10:])
        if E < 5: continue
        h = O / E; dev = 0.0
        for b0, b1 in zip(edges, edges[1:]):
            if b0 < 10 or b0 >= 3000: continue
            o, x = sum(obs[b0:b1]), h * sum(e[b0:b1])
            if x > 0: dev += 2 * ((o * math.log(o / x) if o else 0) - (o - x))
        if best is None or dev < best[2]: best = (h, g, dev)
    e0 = [dens[s] * npair[s] * fa * fb for s in range(3000)]
    rn = sum(obs[10:1000]) / sum(e0[10:1000]) if sum(e0[10:1000]) >= 5 else None
    rf = sum(obs[1000:3000]) / sum(e0[1000:3000]) if sum(e0[1000:3000]) >= 5 else None
    ea = eo = 0.0                                    # expected in the aligned / offset classes at s = 1-3 Mb
    for s in range(1000, 3000):
        lo, hi = max(0, s - lb + 1), min(s, la - 1)
        w = dens[s] * fa * fb
        ea += w * span(lo, hi, (s - 499 + 1) // 2, (s + 499) // 2)
        eo += w * (span(lo, hi, 0, (s - 1000) // 2) + span(lo, hi, (s + 1000 + 1) // 2, s))
    bal = (al / ea) / (of / eo) if ea >= 5 and eo >= 5 and of > 0 else None
    return best, rn, rf, bal, sum(obs[10:3000])
fmt = lambda x, d=2: f"{x:.{d}f}" if x is not None else "NA"
with open(f"{a.prefix}.tsv", "w") as fh:
    fh.write("case\tcontig_a\tend_a\tcontig_b\tend_b\tlength_a_Mb\tlength_b_Mb\torientation\th\tgap_kb\tratio_10kb-1Mb"
             "\tratio_1-3Mb\tbalance\tcontacts\tbest_orientation\n")
    for kind, c1, e1, c2, e2 in cases:
        res = {}
        for o1 in "LR":
            for o2 in "LR": res[(o1, o2)] = fit(c1, o1, c2, o2)
        top = max(res, key=lambda o: (res[o][1] or 0))   # largest near-range ratio
        for (o1, o2), (best, rn, rf, bal, n) in res.items():
            h, g = (best[0], best[1]) if best else (None, None)
            tag = "tested join" if (o1, o2) == (e1, e2) else "other"
            fh.write(f"{kind}\t{c1}\t{e1}\t{c2}\t{e2}\t{length[c1]/1e6:.2f}\t{length[c2]/1e6:.2f}\t{o1}-{o2} ({tag})\t{fmt(h)}"
                     f"\t{g if g is not None else 'NA'}\t{fmt(rn)}\t{fmt(rf)}\t{fmt(bal)}\t{n}\t{'yes' if (o1, o2) == top else ''}\n")
print(f"{sum(c[0] == 'capped' for c in cases)} capped pairs and {refs} reference joins tested; see {a.prefix}.tsv")
