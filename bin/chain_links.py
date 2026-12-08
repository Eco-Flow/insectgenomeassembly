#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Chain rule (step 6e; added 11 Nov 2026, revised the same day after the first L. flavolineata run): put the chains of
each Hi-C group in order by the contacts between their ends.

Why. Step 6e builds chromosomes from chains of tested contig joins. A group's chains could so far be connected only as
two telomere-capped arms; every other chain became an unlocalized piece of its chromosome. With long contigs a group holds
one to three chains (P. dominula, N50 5.9 Mb). With short ones it holds many: L. flavolineata (contig N50 0.45 Mb, YaHS
921 scaffolds for 13 chromosomes) had 13 chromosomes holding 94.6 Mb and 204.8 Mb unlocalized in 205 chains (first run,
11 Nov 2026). A prototype on the 250-kb contact map found 23 mutual-best chain-end pairs, 18 of them with end contigs
within three places of each other in the old assembly's contig order (a check only; the old order is not used).

Rule. The units are the chains of a first-pass layout (auto_curate.py without this rule): every chain of a group, whether
it went into a chromosome, an unlocalized line or an unplaced line. The two arms of a 'two one-capped chains' chromosome
are two units: only their telomeres put them together, so the chain rule may still fill the space between them.
  free ends    a chain end is free unless telomere-capped (an array >= 2 kb facing out within 10 kb, as auto_curate.py):
               telomeres stay chromosome ends
  chains       units joined by this rule become one chain, and every score and test below is of whole chains: after a
               join the chain's end is judged on up to 1 Mb of the chain, not on the last unit alone
  end score    contacts between the terminal windows of two free chain ends (up to 1 Mb, at most half the chain), over
               what the between-group background predicts for windows of that size and coverage: about 1 = different
               chromosomes, as the 6b grouping score
  candidates   two free ends of different chains of one 6b group, both chains >= 50 kb (the junction test's minimum),
               each end the other's best partner among the group's free ends still open (mutual best), with score >= 3
               (the grouping's stop value) and >= 20 contacts
  test         the junction test of junction_test.py at the chain level: contacts across the junction by implied
               distance (each read's distance from its chain end, summed) against the contact-vs-distance curve of the
               units >= 1 Mb, within 1 Mb (near) and at 1-3 Mb (far); 'linked' or 'far only' (an unassembled or unmappable
               stretch between the two, such as satellite) is joined, anything else is not, with the controls and
               thresholds of junction_test.py (pos: random cuts inside units >= 2 Mb; neg: free ends of units in
               different groups). Also as junction_test.py: a far ratio above 4x the positive controls' median is 'far
               excess' and not joined - more contact at 1-3 Mb than adjacent sequence gives means the far parts of the two
               chains are closer than this join would put them (the other orientation, or one belongs inside the other)
  rounds       joined chains merge; a pair that fails is tried again only after one of its chains has grown; mutual
               bests are found again among the free ends, until no pair is left. No join closes a loop.
The joins go back to auto_curate.py (--chain-joins) as joins between piece ends; its chromosome rules then apply as before.

Revisions after the first L. flavolineata run (11 Nov 2026; 54 chain joins, 225.5 Mb in chromosomes, 71.3 Mb unlocalized):
  1. units were the layout's lines, so a 'two one-capped chains' chromosome was one unit capped at both ends: in G01 the
     two arms (18.9 Mb) were closed while 18.2 Mb of the group's chains stayed unlocalized. Units are now chains.
  2. after a join, the chain end was still scored and tested on its last unit alone; where that unit was small the end
     was judged on a few kb and failed (G03, G05, G08, G10: 8.3-13.6 Mb chains left beside their chromosome). Joined
     units now merge into one chain.
  3. units < 50 kb were candidates: they have the highest scores (smallest windows) but cannot pass the test (80 of the
     151 pairs tested were 'too short'). They are no longer candidates.
  4. five joins with far ratios of 4.7-19.5 (positive controls about 1) were accepted; on the 250-kb map the shorter
     chain's contacts peaked 0.5-1.75 Mb from the junction, not at it. Now 'far excess'.
  5. a 616-bp telomere-like array (ptg000057l_1) counted as a cap, giving G12 three capped chains and so three
     chromosome lines; every other capped contig end in L. flavolineata has >= 2.8 kb (P. dominula: two ends with
     0.74 and 0.79 kb, all others >= 3.4 kb). Caps that decide the layout now need >= 2 kb, the length step 6b already
     uses for a telomere tail.

Usage: python3 chain_links.py mapped.pairs.gz contigs.genome pass1.agp pass1.layout.tsv contigs.telomeres.bed
       [--window 1000000] [--min-score 3] [--min-contacts 20] [--min-side 50000] [--min-telomere 2000] [--controls 100]
       [--seed 1] [--prefix chain_links]
Output: <prefix>.tsv (every chain-end pair tested, and the controls), <prefix>.joins.tsv (the joins, as piece ends, for
        auto_curate.py --chain-joins); summary on stdout
"""
import gzip, argparse, collections, random, statistics, bisect
from array import array

ap = argparse.ArgumentParser()
for x in ("pairs", "lengths", "agp", "layout", "telomeres"): ap.add_argument(x)
ap.add_argument("--window", type=int, default=1000000); ap.add_argument("--min-score", type=float, default=3.0)
ap.add_argument("--min-contacts", type=int, default=20); ap.add_argument("--min-side", type=int, default=50000)
ap.add_argument("--min-telomere", type=int, default=2000)
ap.add_argument("--controls", type=int, default=100); ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--prefix", default="chain_links")
a = ap.parse_args()
random.seed(a.seed)
K, SMAX = 1000, 3000                      # 1-kb units; contacts counted up to 3 Mb
REACH = SMAX * K
clen = {l.split()[0]: int(l.split()[1]) for l in open(a.lengths) if l.strip()}

# ---- units: the chains of the first-pass layout lines that belong to a group, with their components
#      (contig, 1-based start, end, orientation); a line's chains are the ' | '-separated parts of its layout column
line_comp = collections.defaultdict(list)
for l in open(a.agp):
    f = l.rstrip("\n").split("\t")
    if l.startswith("#") or len(f) < 9 or f[4] != "W": continue
    line_comp[f[0]].append((f[5], int(f[6]), int(f[7]), f[8]))
comp, ugroup, uline = {}, {}, {}
for l in list(open(a.layout))[1:]:
    f = l.rstrip("\n").split("\t")
    name, role, grp, lay = f[1], f[2], f[3], f[8]
    if not grp or role not in ("chrom", "unloc", "unplaced"): continue
    sizes = [len(p.split()) for p in lay.split(" | ")]
    cs = line_comp[name]
    if sum(sizes) != len(cs): raise SystemExit(f"{a.layout} and {a.agp} disagree for {name}")
    k = 0
    for i, n in enumerate(sizes, 1):
        u = name if len(sizes) == 1 else f"{name}/{i}"
        comp[u], ugroup[u], uline[u] = cs[k:k + n], grp, name; k += n
units = list(comp)
ulen, where = {}, collections.defaultdict(list)                        # contig -> [(start, end, unit, unit start, o)]
for u in units:
    x = 0
    for c, s, e, o in comp[u]:
        where[c].append((s, e, u, x + 1, o)); x += e - s + 1
    ulen[u] = x
for c in where: where[c].sort()
wstart = {c: [x[0] for x in v] for c, v in where.items()}
def locate(c, p):   # contig position (1-based) -> (unit, position along the unit), or None
    v = where.get(c)
    if not v: return None
    i = bisect.bisect_right(wstart[c], p) - 1
    if i < 0 or p > v[i][1]: return None
    s, e, u, us, o = v[i]
    return u, (us + p - s) if o == "+" else (us + e - p)

# ---- caps: an array >= --min-telomere facing out within 10 kb of the piece end (as auto_curate.cap)
tel = collections.defaultdict(list)
for l in open(a.telomeres):
    f = l.rstrip("\n").split("\t")
    if len(f) >= 6 and int(f[2]) - int(f[1]) >= a.min_telomere: tel[f[0]].append((int(f[1]), int(f[2]), f[5]))
def term(u, side):  # the piece at this unit end (contig, 1-based start, end) and which of its own ends faces out
    c, s, e, o = comp[u][0] if side == "L" else comp[u][-1]
    return c, s, e, (("L" if o == "+" else "R") if side == "L" else ("R" if o == "+" else "L"))
def capped(u, side, w=10000):
    c, s, e, ps = term(u, side); s0 = s - 1
    if ps == "L": return any(st == "-" and b < s0 + w and en > s0 for b, en, st in tel[c])
    return any(st == "+" and en > e - w and b < e for b, en, st in tel[c])
pname = lambda c, s, e: c if (s == 1 and e == clen[c]) else f"{c}:{s}-{e}"   # auto_curate.py's piece names
free = [(u, s) for u in units for s in "LR" if not capped(u, s)]

# ---- controls, chosen before reading (as junction_test.py)
big = [u for u in units if ulen[u] >= 2000000]
pos_ctl = collections.defaultdict(list)
for _ in range(a.controls if big else 0):
    u = random.choice(big); pos_ctl[u].append(random.randint(500000, ulen[u] - 500000))
for u in pos_ctl: pos_ctl[u].sort()
ctl_hist = {(u, x): [0] * SMAX for u in pos_ctl for x in pos_ctl[u]}
negpool, neg, tries = [e for e in free if ulen[e[0]] >= 1000000], set(), 0
while len(neg) < a.controls and tries < 100000 and len(negpool) > 1:
    tries += 1; x, y = random.sample(negpool, 2)
    if ugroup[x[0]] != ugroup[y[0]]: neg.add(tuple(sorted((x, y))))
negunits = {tuple(sorted((x[0], y[0]))) for x, y in neg}

# ---- read the pairs (unique on both sides)
intra, T = collections.Counter(), collections.Counter()
hist = {u: [0] * SMAX for u in units if ulen[u] >= 1000000}              # intra-unit distances, for the curve
store = collections.defaultdict(lambda: array("i"))                     # unit pair -> positions, same group (+ controls)
ntrans = 0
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
        r1, r2 = locate(f[ix[0]], int(f[ix[1]])), locate(f[ix[2]], int(f[ix[3]]))
        if r1 is None or r2 is None:
            if r1: T[r1[0]] += 1
            if r2: T[r2[0]] += 1
            continue
        (u1, q1), (u2, q2) = r1, r2
        if u1 == u2:
            intra[u1] += 1
            lo, hi = (q1, q2) if q1 < q2 else (q2, q1); s = (hi - lo) // K
            if s < SMAX:
                if u1 in hist: hist[u1][s] += 1
                cl = pos_ctl.get(u1)
                if cl:
                    i = bisect.bisect_left(cl, lo + 1)
                    while i < len(cl) and cl[i] <= hi: ctl_hist[(u1, cl[i])][s] += 1; i += 1
            continue
        T[u1] += 1; T[u2] += 1
        key = (u1, u2) if u1 < u2 else (u2, u1)
        same = ugroup[u1] == ugroup[u2]
        if not same: ntrans += 1
        if same or key in negunits:
            if u1 < u2: store[key].extend((q1, q2))
            else: store[key].extend((q2, q1))

# ---- coverage factors, contact curve, between-group background
rate = {u: (2 * intra[u] + T[u]) / ulen[u] for u in units}
cu = [u for u in units if ulen[u] >= 1000000] or units
med = statistics.median(rate[u] for u in cu) or 1
fac = {u: max(rate[u] / med, 0.05) for u in units}
edges = [0, 10, 20, 50, 100, 200, 500, 1000, 2000, 3000]
good = [u for u in hist if fac[u] >= 0.5]
dens = [0.0] * SMAX
for b0, b1 in zip(edges, edges[1:]):
    o = sum(hist[u][s] for u in good for s in range(b0, b1))
    n = sum((ulen[u] // K - s) * fac[u] ** 2 for u in good for s in range(b0, min(b1, ulen[u] // K)))
    for s in range(b0, b1): dens[s] = o / n if n else 0.0
A = {u: ulen[u] * fac[u] for u in units}
per_g = collections.Counter()
for u in units: per_g[ugroup[u]] += A[u]
denom = (sum(A.values()) ** 2 - sum(v * v for v in per_g.values())) / 2
bg = ntrans / denom if denom else 0
if not bg: raise SystemExit("no between-group contacts: cannot score chain ends")

# ---- chains: lists of (unit, orientation); positions along a chain are 1-based, units end to end
flip = lambda m: [(u, "-" if o == "+" else "+") for u, o in reversed(m)]
mlen = lambda m: sum(ulen[u] for u, _ in m)
def mend(m, side):   # the unit end at this end of a chain
    u, o = m[0] if side == "L" else m[-1]
    return (u, "L" if o == "+" else "R") if side == "L" else (u, "R" if o == "+" else "L")
def endfac(m, side, span):   # coverage factor over the chain's terminal span
    got, acc = 0, 0.0
    for u, _ in (m if side == "L" else m[::-1]):
        t = min(ulen[u], span - got); acc += t * fac[u]; got += t
        if got >= span: break
    return acc / got if got else 1.0
def cross(m1, m2):   # contacts between two chains, as chain positions (p1, p2), from units within 3 Mb of a chain end
    def lay(m):
        x, out, L = 0, [], mlen(m)
        for u, o in m:
            if x < REACH or x + ulen[u] > L - REACH: out.append((u, x, o))
            x += ulen[u]
        return out
    pts = []
    for u1, x1, o1 in lay(m1):
        for u2, x2, o2 in lay(m2):
            sw = u1 > u2; arr = store.get((u2, u1) if sw else (u1, u2))
            if not arr: continue
            n1, n2 = ulen[u1] + 1, ulen[u2] + 1
            for i in range(0, len(arr), 2):
                q1, q2 = (arr[i + 1], arr[i]) if sw else (arr[i], arr[i + 1])
                pts.append((x1 + q1 if o1 == "+" else x1 + n1 - q1, x2 + q2 if o2 == "+" else x2 + n2 - q2))
    return pts
win = lambda m: min(a.window, mlen(m) // 2)
def scores(m1, m2):   # (contacts, score) for each pair of chain ends
    L1, L2, w1, w2 = mlen(m1), mlen(m2), win(m1), win(m2); n = collections.Counter()
    for p1, p2 in cross(m1, m2):
        for s1, d1 in (("L", p1 - 1), ("R", L1 - p1)):
            if d1 < w1:
                for s2, d2 in (("L", p2 - 1), ("R", L2 - p2)):
                    if d2 < w2: n[(s1, s2)] += 1
    return {(s1, s2): (n[(s1, s2)], n[(s1, s2)] / (bg * w1 * endfac(m1, s1, w1) * w2 * endfac(m2, s2, w2)))
            for s1 in "LR" for s2 in "LR"}

# ---- the junction test at the chain level (as junction_test.py)
def npairs(s, la, lb):
    return max(0, min(s, la - 1) - max(0, s - lb + 1) + 1)
def ratios(obs, la, lb, fa, fb):
    exp = [dens[s] * npairs(s, la, lb) * fa * fb for s in range(SMAX)]
    r = lambda b0, b1: (sum(obs[b0:b1]) / sum(exp[b0:b1])) if sum(exp[b0:b1]) >= 5 else None
    return r(10, 1000), r(1000, 3000), sum(obs[10:1000])
def test(m1, s1, m2, s2):
    L1, L2, obs = mlen(m1), mlen(m2), [0] * SMAX
    for p1, p2 in cross(m1, m2):
        s = ((p1 - 1 if s1 == "L" else L1 - p1) + (p2 - 1 if s2 == "L" else L2 - p2)) // K
        if s < SMAX: obs[s] += 1
    near, far, nn = ratios(obs, L1 // K, L2 // K, endfac(m1, s1, REACH), endfac(m2, s2, REACH))
    return near, far, nn, min(L1, L2)
pc = [ratios(h, x // K, (ulen[u] - x) // K, fac[u], fac[u]) for (u, x), h in ctl_hist.items() if fac[u] >= 0.5]
pos = sorted(r[0] for r in pc if r[0] is not None)
posfar = sorted(r[1] for r in pc if r[1] is not None)
negr = sorted(r for r in (test([(x[0], "+")], x[1], [(y[0], "+")], y[1])[0] for x, y in neg) if r is not None)
q = lambda v, p: v[min(len(v) - 1, int(p * len(v)))] if v else float("nan")
LINK = 0.25 * (statistics.median(pos) if pos else 1)
HIGH = 4 * (statistics.median(posfar) if posfar else 1)
base = q(negr, 0.95)
def verdict(near, far, short):
    if near is None or short < a.min_side: return "too short to test"
    if far is not None and far > HIGH: return "far excess"
    if near >= LINK and (far is None or far >= LINK): return "linked"
    if far is not None and far >= LINK: return "far only"
    if near <= base: return "not linked"
    return "weak"

# ---- rounds of mutual-best pairs between chains
chains, nid = {}, 0
def add(m):
    global nid
    nid += 1; chains[nid] = m; return nid
for u in units: add([(u, "+")])
cgroup = lambda c: ugroup[chains[c][0][0]]
desc = lambda m: " ".join(u + o for u, o in m)
cache, rejected, rows, joins, rnd = {}, set(), [], [], 0
fmt = lambda x: f"{x:.2f}" if x is not None else "NA"
ename = lambda e: f"{e[0]}:{e[1]}"
while True:
    rnd += 1
    bygrp = collections.defaultdict(list)
    for c, m in chains.items():
        if mlen(m) >= a.min_side: bygrp[cgroup(c)].append(c)
    cands = collections.defaultdict(list)                                # (chain, side) -> [(score, (chain, side))]
    for g, cs in bygrp.items():
        for i, c1 in enumerate(cs):
            for c2 in cs[i + 1:]:
                if (c1, c2) not in cache: cache[(c1, c2)] = scores(chains[c1], chains[c2])
                for (s1, s2), (n, sc) in cache[(c1, c2)].items():
                    e1, e2 = (c1, s1), (c2, s2)
                    if n < a.min_contacts or sc < a.min_score or frozenset((e1, e2)) in rejected: continue
                    if capped(*mend(chains[c1], s1)) or capped(*mend(chains[c2], s2)): continue
                    cands[e1].append((sc, e2)); cands[e2].append((sc, e1))
    best, second = {}, {}
    for e, v in cands.items():
        v.sort(reverse=True); best[e] = v[0][1]; second[e] = v[1][0] if len(v) > 1 else 0.0
    def pair_score(k):
        (c1, s1), (c2, s2) = sorted(k); return cache[(c1, c2)][(s1, s2)][1]
    mutual = sorted({frozenset((e, f)) for e, f in best.items() if best.get(f) == e}, key=pair_score, reverse=True)
    if not mutual: break
    for k in mutual:
        (c1, s1), (c2, s2) = sorted(k)
        if c1 not in chains or c2 not in chains: continue                # a join earlier in this round changed a chain
        m1, m2 = chains[c1], chains[c2]
        n, sc = cache[(c1, c2)][(s1, s2)]
        near, far, nn, short = test(m1, s1, m2, s2); v = verdict(near, far, short)
        joined = v in ("linked", "far only")
        u1, u2 = mend(m1, s1), mend(m2, s2)
        rows.append([ename(u1), ename(u2), cgroup(c1), mlen(m1) // K, mlen(m2) // K, n, f"{sc:.1f}",
                     f"{second[(c1, s1)]:.1f}", f"{second[(c2, s2)]:.1f}", rnd, fmt(near), fmt(far), nn, short // K, v,
                     "yes" if joined else "no", desc(m1), desc(m2)])
        if joined:
            joins.append((u1, u2, v, near, far, sc))
            del chains[c1], chains[c2]
            add((m1 if s1 == "R" else flip(m1)) + (m2 if s2 == "L" else flip(m2)))
        else:
            rejected.add(k)

with open(f"{a.prefix}.tsv", "w") as fh:
    fh.write("end_a\tend_b\tgroup\tchain_a_kb\tchain_b_kb\tcontacts_in_windows\tscore\tsecond_best_a\tsecond_best_b\tround"
             "\tratio_10kb-1Mb\tratio_1-3Mb\tcontacts_10kb-1Mb\tshorter_chain_kb\tverdict\tjoined\tchain_a\tchain_b\n")
    for r in rows: fh.write("\t".join(str(x) for x in r) + "\n")
    for x, y in sorted(neg):
        near, far, nn, short = test([(x[0], "+")], x[1], [(y[0], "+")], y[1])
        fh.write(f"{ename(x)}\t{ename(y)}\tneg_control\t{ulen[x[0]] // K}\t{ulen[y[0]] // K}\t\t\t\t\t\t{fmt(near)}\t{fmt(far)}"
                 f"\t{nn}\t{short // K}\t\t\t{x[0]}\t{y[0]}\n")
with open(f"{a.prefix}.joins.tsv", "w") as fh:
    fh.write("piece_a\tend_a\tpiece_b\tend_b\tverdict\tratio_10kb-1Mb\tratio_1-3Mb\tscore\tunit_end_a\tunit_end_b\n")
    for e1, e2, v, near, far, sc in joins:
        c1, s1, t1, p1 = term(*e1); c2, s2, t2, p2 = term(*e2)
        fh.write(f"{pname(c1, s1, t1)}\t{p1}\t{pname(c2, s2, t2)}\t{p2}\t{v}\t{fmt(near)}\t{fmt(far)}\t{sc:.1f}\t{ename(e1)}\t{ename(e2)}\n")

print(f"units (chains of the first-pass layout): {len(units)} in {len(set(ugroup.values()))} groups; free ends {len(free)}; "
      f">= {a.min_side // 1000} kb: {sum(ulen[u] >= a.min_side for u in units)}; contact curve from {len(good)} units >= 1 Mb")
print(f"'linked' needs ratio >= {LINK:.2f}; 'far excess' above {HIGH:.2f}; controls: pos n={len(pos)}"
      + (f", median {statistics.median(pos):.2f} (1-3 Mb: {statistics.median(posfar):.2f})" if pos and posfar else "")
      + f"; neg n={len(negr)}" + (f", median {statistics.median(negr):.2f}, 95% {base:.2f}" if negr else ""))
vc = collections.Counter(r[14] for r in rows)
print(f"mutual-best pairs tested: {len(rows)} in {rnd - 1} rounds; " + ", ".join(f"{v}: {k}" for v, k in vc.most_common()))
print(f"chain joins: {len(joins)} ({sum(j[2] == 'far only' for j in joins)} far only); chains left in groups: {len(chains)}")
