#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Test proposed joins and cuts against the genome's own Hi-C contact-vs-distance curve.
For a join of two contig ends (or a cut inside a contig), the contacts across the junction are counted by implied
distance (distance of each read from the junction, summed) and compared with what the intra-contig curve P(s) predicts
for two pieces lying end to end. Ratio about 1: the pieces are adjacent. Ratio near the trans background: not linked.
Telomere clustering in the nucleus raises contacts between chromosome ends only near the ends, so a real join must
also hold at 1-3 Mb (ratio_far). The reverse, contact below the linked threshold within 1 Mb but above it at 1-3 Mb
('far only'), is what an unassembled or unmappable stretch at the junction gives, such as centromeric satellite with no
unique pairs: inside the P. dominula T2T contig_266, across 0.8 Mb of 169-bp satellite, 0.01 and 0.30 (10 Nov 2026).
A cut is verified only when contact across is at background within 1 Mb and does not hold at 1-3 Mb ('not linked');
a 'far only' join is made after the linked ones (auto_curate.py). Each candidate is judged against controls drawn from
the same data:
  pos  random cuts inside well-covered contigs >= 2 Mb (truly adjacent: ratio about 1)
  neg  random pairs of uncapped ends of different contigs >= 1 Mb, less any pair whose contact holds at 1-3 Mb
       (ratio_far >= the linked threshold: possibly true neighbours)
  negT the same for telomere-capped ends (the telomere-clustering baseline)
  No control, threshold or decision uses the old assembly; --oldchr only labels the rows.
Candidates: YaHS contig breaks (--agp-ec), YaHS joins (--agp), mutual-best end links (--end-links), --extra TSV lines
"join A L B R" or "cut C pos". Only pairs unique on both sides (UU/UR/RU).
--cuts (11 Nov 2026): the verified cuts (6b's cuts.tsv). A join is then tested on the piece at each joined end, as the
layout will hold it, not on the whole contig. Without this, the 1-3 Mb ratio of a join at a cut contig reached past the
cut into the other chromosome: L. flavolineata ptg000070l_1:L-ptg000659l_1:R scored 1.21 within 1 Mb but 0.01 at
1-3 Mb (ptg000070l_1 is old1 sequence, a 40-kb telomere, then old3 sequence, cut at 332 kb), so the join was refused.
'far excess' (11 Nov 2026): a join whose 1-3 Mb ratio is above 4x the positive controls' 1-3 Mb median (the mirror of
the linked threshold, a quarter of their median) is not made: more contact at 1-3 Mb than adjacent sequence gives means
the far parts of the two pieces are closer than the join would put them (the other orientation, or one belongs inside
the other). Found in the chain rule (chain_links.py, L. flavolineata: five chain joins with 4.7-19.5, the shorter
chain's contacts peaking 0.5-1.75 Mb from the junction); kept here so both levels apply one test. First runs:
L. flavolineata one join (ptg002442l_1-ptg000579l_1, 6.55, proposed by YaHS and as a mutual-best end link), P. dominula
none.
14 Nov 2026 (V. germanica, first DToL kit):
- The neg/negT controls were drawn only from contigs whose old-chromosome label starts with "old" (old1, old2, ... in
  the lab assemblies). DToL chromosomes are accessions (HG996528.1), so there were no controls, the background was
  undefined and no cut could be verified: every YaHS break came out 'weak'. Now drawn from the raw data alone: pairs of
  ends of different contigs, without the old assembly; the few pairs that are true neighbours are removed by their
  own contact at 1-3 Mb, the test's sign of adjacency (telomere clustering raises contact only near the ends).
- --satellite: a cut within --sat-pad (10 kb) of a satellite array is not tested ('in satellite (not tested)'),
  unless it is also within 10 kb of an internal telomere array >= 2 kb (16 Nov 2026: in V. crabro a third of the
  contigs is satellite, and a telomere-to-telomere join inside satellite, as V. germanica's chr04, must still be tested;
  no break in the four earlier genomes was affected).
- 17 Nov 2026: a cut is tested only when both sides hold >= 50% non-satellite sequence within 1 Mb of it ('satellite on
  one side (not testable)' otherwise). Where one side is mostly satellite the test sees almost no unique pairs and
  scores 0.00, which is no evidence of a misjoin: two V. crabro cuts were made that way (ptg000038l_1 at 4,806,000,
  3-6% non-satellite; ptg000012l_1 at 7,991,687, 28% on one side). Every other cut in the five genomes had 59-100%.
  Satellite has no unique pairs, so contact across it is low whether or not the sequence belongs together, and the
  test's expected counts do not allow for it. In V. germanica 9 of the 10 YaHS breaks lay inside 165-bp satellite
  arrays (0.00 within 1 Mb, 0.00-0.03 at 1-3 Mb), among them the middle of chr01, which matches iyVesGerm1.1's
  HG996528.1 end to end.
- A verified cut within 10 kb of an internal telomere array (>= 2 kb) is moved to the edge the array faces, so the
  whole array stays with the piece whose end it caps: '+' (right-end orientation) cut at its end, '-' at its start.
  V. germanica ptg000022l_1: hifiasm joined iyVesGerm1.1's HG996544.1 and HG996535.1 at a 9.3-kb telomere array
  (5,252,551-5,261,851); YaHS breaks at 5,257,000, inside it; the cut goes at 5,261,851.
Usage: python3 junction_test.py mapped.pairs.gz contigs.genome --telomeres t.bed [--oldchr old.bed] [--agp-ec ec.agp]
       [--agp yahs.agp] [--end-links grouping.end_links.tsv] [--extra extra.tsv] [--cuts cuts.tsv]
       [--satellite contigs.satellite.bed] [--prefix junctions]
Output: <prefix>.tsv (one row per candidate and control), <prefix>.cuts.tsv (cuts to apply), summary on stdout
"""
import sys, gzip, argparse, collections, random, statistics, bisect, math
from array import array
ap = argparse.ArgumentParser(); ap.add_argument("pairs"); ap.add_argument("lengths")
ap.add_argument("--telomeres", required=True); ap.add_argument("--oldchr")   # labels only
ap.add_argument("--agp-ec"); ap.add_argument("--agp"); ap.add_argument("--end-links"); ap.add_argument("--extra")
ap.add_argument("--cuts"); ap.add_argument("--satellite"); ap.add_argument("--sat-pad", type=int, default=10000)
ap.add_argument("--prefix", default="junctions"); ap.add_argument("--controls", type=int, default=100)
ap.add_argument("--min-side", type=int, default=50000); ap.add_argument("--seed", type=int, default=1)
a = ap.parse_args()
random.seed(a.seed)
K = 1000                                   # work in 1-kb units
length = {l.split()[0]: int(l.split()[1]) for l in open(a.lengths) if l.strip()}
capped, old = set(), collections.defaultdict(collections.Counter)
tel_int = collections.defaultdict(list)   # internal telomere arrays >= 2 kb: (start, end, orientation), BED coordinates
for l in open(a.telomeres):
    f = l.rstrip("\n").split("\t")
    if (f[3], f[5]) in (("left_end", "-"), ("right_end", "+")): capped.add((f[0], "L" if f[3] == "left_end" else "R"))
    if f[3] == "internal" and int(f[2]) - int(f[1]) >= 2000: tel_int[f[0]].append((int(f[1]), int(f[2]), f[5]))
sat = collections.defaultdict(list)
if a.satellite:
    for l in open(a.satellite):
        f = l.split("\t")
        if len(f) >= 3: sat[f[0]].append((int(f[1]), int(f[2])))
in_sat = lambda c, x: any(s - a.sat_pad <= x <= e + a.sat_pad for s, e in sat.get(c, ()))
near_tel = lambda c, x: any(s - 10000 <= x <= e + 10000 for s, e, o in tel_int.get(c, ()))
def unique_share(c, x, w=1000000):   # non-satellite share within w of x, on the left and on the right
    out = []
    for lo, hi in ((max(0, x - w), x), (x, min(length[c], x + w))):
        if hi <= lo: out.append(0.0); continue
        cov = sum(max(0, min(e, hi) - max(s, lo)) for s, e in sat.get(c, ()))
        out.append(1 - cov / (hi - lo))
    return out
def snap(c, x):   # a cut at or near an internal telomere array goes to the edge the array faces
    for s, e, o in tel_int.get(c, ()):
        if s - 10000 <= x <= e + 10000: return e if o == "+" else s
    return x
for l in (open(a.oldchr) if a.oldchr else ()):
    f = l.split("\t"); old[f[0]][f[3]] += int(f[2]) - int(f[1])
oldlab = lambda c: old[c].most_common(1)[0][0] if old[c] else "-"
cutpos = collections.defaultdict(list)   # verified cuts (--cuts): joins are tested on the piece at each joined end
if a.cuts:
    for l in open(a.cuts):
        f = l.split()
        if len(f) > 1 and f[0] in length and f[1].isdigit() and 0 < int(f[1]) < length[f[0]]: cutpos[f[0]].append(int(f[1]))
def end_span(c, side):   # 1-based first and last position of the piece at this contig end (a cut at x ends the piece at x)
    cs = sorted(cutpos.get(c, ()))
    if not cs: return 1, length[c]
    return (1, cs[0]) if side == "L" else (cs[-1] + 1, length[c])
# ---- candidates
cand = []   # (kind, source, a, enda_or_pos, b, endb)
if a.agp_ec:
    pieces = collections.defaultdict(list)
    for l in open(a.agp_ec):
        f = l.rstrip("\n").split("\t")
        if not l.startswith("#") and len(f) >= 9 and f[4] == "W": pieces[f[5]].append((int(f[6]), int(f[7])))
    for c, pc in pieces.items():
        for s, e in sorted(pc)[:-1]: cand.append(("cut", "yahs_break", c, e, None, None))
def agp_joins(fn):
    items = collections.defaultdict(list)
    for l in open(fn):
        f = l.rstrip("\n").split("\t")
        if not l.startswith("#") and len(f) >= 9 and f[4] == "W": items[f[0]].append((f[5], f[8]))
    for s, it in items.items():
        for (c1, o1), (c2, o2) in zip(it, it[1:]): yield c1, "R" if o1 == "+" else "L", c2, "L" if o2 == "+" else "R"
if a.agp:
    for c1, e1, c2, e2 in agp_joins(a.agp): cand.append(("join", "yahs_join", c1, e1, c2, e2))
def to_contig_end(name, side):   # pieces of cut contigs are named contig:start-end; only true contig ends are tested
    if name in length or ":" not in name: return name, side
    c, rng = name.rsplit(":", 1); s, e = (int(x) for x in rng.split("-"))
    return (c, side) if (side == "L" and s == 1) or (side == "R" and e == length.get(c)) else ("-", side)
if a.end_links:
    seen = set()
    for l in open(a.end_links):
        f = l.rstrip("\n").split("\t")
        if f[0] == "end" or len(f) < 11 or f[10] != "yes": continue
        (c1, e1), (c2, e2) = [to_contig_end(*x.replace("(T)", "").rsplit(":", 1)) for x in (f[0], f[3])]
        key = tuple(sorted(((c1, e1), (c2, e2))))
        if key not in seen and c1 in length and c2 in length: seen.add(key); cand.append(("join", "mutual_best", c1, e1, c2, e2))
if a.extra:
    for l in open(a.extra):
        f = l.split()
        if f and f[0] == "join": cand.append(("join", "extra", f[1], f[2], f[3], f[4]))
        elif f and f[0] == "cut": cand.append(("cut", "extra", f[1], int(f[2]), None, None))
# controls (chosen by length now; coverage is checked after reading)
big = [c for c in length if length[c] >= 2000000]
for _ in range(a.controls if big else 0):
    c = random.choice(big); cand.append(("cut", "pos", c, random.randint(500000, length[c] - 500000), None, None))
ends = [(c, e) for c in length if length[c] >= 1000000 for e in "LR"]
for src, pool in (("neg", [x for x in ends if x not in capped]), ("negT", [x for x in ends if x in capped])):
    tries = got = 0
    while got < a.controls and tries < 100000 and len(pool) > 1:
        tries += 1; x, y = random.sample(pool, 2)
        if x[0] != y[0]: cand.append(("join", src, x[0], x[1], y[0], y[1])); got += 1
cut_contigs = {x[2] for x in cand if x[0] == "cut"}
join_pairs = {tuple(sorted((x[2], x[4]))) for x in cand if x[0] == "join"}
# ---- read the pairs: coverage per contig, the intra curve, and positions for every candidate
intra, T = collections.Counter(), collections.Counter()
pos_intra = collections.defaultdict(lambda: array("i"))
pos_join = collections.defaultdict(lambda: array("i"))
curve_contigs = {c for c in length if length[c] >= 1000000}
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
            if c1 in curve_contigs or c1 in cut_contigs: pos_intra[c1].extend((min(p1, p2), max(p1, p2)))
        else:
            T[c1] += 1; T[c2] += 1
            if ((c1, c2) if c1 < c2 else (c2, c1)) in join_pairs:
                if c1 < c2: pos_join[(c1, c2)].extend((p1, p2))
                else: pos_join[(c2, c1)].extend((p2, p1))
rate = {c: (2 * intra[c] + T[c]) / length[c] for c in length}
med = statistics.median(rate[c] for c in curve_contigs)
fac = {c: rate[c] / med for c in length}
# ---- intra-contig curve P(s) per log bin: contacts / (position pairs at that distance x coverage^2)
edges = [0, 10, 20, 50, 100, 200, 500, 1000, 2000, 3000]          # kb
SMAX = edges[-1]
good = [c for c in curve_contigs if fac[c] >= 0.5]
obs_s, opp_s = [0] * SMAX, [0.0] * SMAX
for c in good:
    p = pos_intra[c]; Lk = length[c] // K
    for i in range(0, len(p), 2):
        s = (p[i + 1] - p[i]) // K
        if s < SMAX: obs_s[s] += 1
    for s in range(min(SMAX, Lk)): opp_s[s] += (Lk - s) * fac[c] ** 2
dens = [0.0] * SMAX
for b0, b1 in zip(edges, edges[1:]):
    o, n = sum(obs_s[b0:b1]), sum(opp_s[b0:b1])
    for s in range(b0, b1): dens[s] = o / n if n else 0.0
def npairs(s, la, lb):   # position pairs (1-kb units) at implied distance s with da < la, db < lb
    return max(0, min(s, la - 1) - max(0, s - lb + 1) + 1)
def test(kind, c1, x1, c2, x2):
    """observed and expected contacts per distance bin; x1/x2 are ends (join) or the cut position (x1)"""
    obs = [0] * SMAX
    if kind == "cut":
        la, lb, fa, fb = x1 // K, (length[c1] - x1) // K, fac[c1], fac[c1]
        p = pos_intra[c1]
        for i in range(0, len(p), 2):
            if p[i] < x1 <= p[i + 1]:
                s = (p[i + 1] - p[i]) // K
                if s < SMAX: obs[s] += 1
    else:
        (lo1, hi1), (lo2, hi2) = end_span(c1, x1), end_span(c2, x2)
        la, lb, fa, fb = (hi1 - lo1 + 1) // K, (hi2 - lo2 + 1) // K, fac[c1], fac[c2]
        key, flip = ((c1, c2), False) if c1 < c2 else ((c2, c1), True)
        p = pos_join[key]
        for i in range(0, len(p), 2):
            q1, q2 = (p[i + 1], p[i]) if flip else (p[i], p[i + 1])
            if not (lo1 <= q1 <= hi1 and lo2 <= q2 <= hi2): continue   # outside the end pieces (beyond a cut)
            d1 = q1 - 1 if x1 == "L" else length[c1] - q1
            d2 = q2 - 1 if x2 == "L" else length[c2] - q2
            s = (d1 + d2) // K
            if s < SMAX: obs[s] += 1
    exp = [dens[s] * npairs(s, la, lb) * fa * fb for s in range(SMAX)]
    r = lambda b0, b1: (sum(obs[b0:b1]) / sum(exp[b0:b1])) if sum(exp[b0:b1]) >= 5 else None
    return r(10, 1000), r(1000, 3000), sum(obs[10:1000]), la, lb
rows = []
for kind, src, c1, x1, c2, x2 in cand:
    if c1 not in length or (c2 and c2 not in length): continue
    if src == "pos" and fac[c1] < 0.5: continue
    near, far, n_near, la, lb = test(kind, c1, x1, c2, x2)
    rows.append([kind, src, c1, x1, c2 or "", x2 or "", near, far, n_near, min(la, lb) * K])
# ---- thresholds from the controls
ctl = lambda src: sorted(r[6] for r in rows if r[1] == src and r[6] is not None)
pos = ctl("pos")
q = lambda v, p: v[min(len(v) - 1, int(p * len(v)))] if v else float("nan")
LINK = 0.25 * (statistics.median(pos) if pos else 1)
# background controls: random end pairs of different contigs, less those whose contact holds at 1-3 Mb (true neighbours)
apart = lambda r: (r[7] < LINK) if r[7] is not None else (r[6] < LINK)
bg = lambda src: sorted(r[6] for r in rows if r[1] == src and r[6] is not None and apart(r))
neg, negT = bg("neg"), bg("negT")
dropped = collections.Counter(r[1] for r in rows if r[1] in ("neg", "negT") and r[6] is not None and not apart(r))
posfar = sorted(r[7] for r in rows if r[1] == "pos" and r[7] is not None)
HIGH = 4 * (statistics.median(posfar) if posfar else 1)
def verdict(r):
    kind, src, c1, x1, c2, x2, near, far, n_near, short = r
    if kind == "cut" and src != "pos" and in_sat(c1, x1) and not near_tel(c1, x1): return "in satellite (not tested)"
    if kind == "cut" and src != "pos" and sat and min(unique_share(c1, x1)) < 0.5: return "satellite on one side (not testable)"
    if near is None or short < a.min_side: return "too short to test"
    capped_pair = kind == "join" and (c1, x1) in capped and (c2, x2) in capped
    base = q(negT if capped_pair else neg, 0.95)
    if kind == "join" and far is not None and far > HIGH: return "far excess"
    if near >= LINK and (far is None or far >= LINK): return "linked"
    if far is not None and far >= LINK: return "far only"   # in cis at 1-3 Mb; the dip is at the junction itself
    if near <= base: return "not linked"
    if capped_pair and near >= LINK and far is not None and far < LINK: return "ends only (telomere clustering?)"
    return "weak"
with open(f"{a.prefix}.tsv", "w") as fh, open(f"{a.prefix}.cuts.tsv", "w") as cf:
    fh.write("kind\tsource\tcontig_a\tend_or_pos\tcontig_b\tend_b\tratio_10kb-1Mb\tratio_1-3Mb\tcontacts_10kb-1Mb"
             "\tshorter_side_kb\tcapped_a\tcapped_b\told_a\told_b\tverdict\n")
    for r in rows:
        v = verdict(r); r.append(v)
        kind, src, c1, x1, c2, x2, near, far, n_near, short = r[:10]
        ca = (c1, x1) in capped if kind == "join" else ""; cb = (c2, x2) in capped if kind == "join" else ""
        fmt = lambda x: f"{x:.2f}" if x is not None else "NA"
        fh.write(f"{kind}\t{src}\t{c1}\t{x1}\t{c2}\t{x2}\t{fmt(near)}\t{fmt(far)}\t{n_near}\t{short // K}\t{ca}\t{cb}"
                 f"\t{oldlab(c1)}\t{oldlab(c2) if c2 else ''}\t{v}\n")
        if kind == "cut" and src not in ("pos",) and v == "not linked":
            x = snap(c1, x1); cf.write(f"{c1}\t{x}\t{src}\n")
            if x != x1: print(f"cut {c1} {x1} moved to {x}, the outer edge of the telomere array there")
if not neg: print("WARNING: no neg controls (uncapped ends of different contigs >= 1 Mb): no cut can be verified")
print(f"contact curve from {len(good)} contigs >= 1 Mb; 'linked' needs ratio >= {LINK:.2f} (a quarter of the median within-contig control); "
      f"'far excess' above {HIGH:.2f} at 1-3 Mb (4x the controls' median there)")
print(f"  background controls left out as possible neighbours (contact holds at 1-3 Mb): neg {dropped['neg']}, negT {dropped['negT']}")
for name, v in (("pos (random cuts inside contigs)", pos), ("neg (uncapped ends, different contigs)", neg),
                ("negT (capped ends, different contigs)", negT)):
    if v: print(f"  control {name}: n={len(v)}, median {statistics.median(v):.2f}, 5-95% {q(v, 0.05):.2f}-{q(v, 0.95):.2f}")
tab = collections.Counter((r[1], r[0], r[-1]) for r in rows if r[1] not in ("pos", "neg", "negT"))
for (src, kind, v), k in sorted(tab.items()): print(f"  {src} {kind}: {v}: {k}")
