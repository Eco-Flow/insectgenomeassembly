#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Group contigs into chromosomes from Omni-C contacts alone, and score every possible contig-end join.
Only pairs unique on both sides (UU/UR/RU) are used.
Score = contacts between two pieces / contacts expected if they were on different chromosomes, i.e. a multiple of the
trans background. Expected = background density x (length x coverage factor) of each piece. The coverage factor is the
contig's contact rate per Mb (all its pairs) over the median; the background is the median normalised density between
contigs >= 500 kb (with ~40 chromosomes, almost all such pairs are on different chromosomes).
Different chromosomes score about 1; pieces of one chromosome score many times higher.
Contigs can first be cut at verified positions (--cuts, from junction_test.py); each piece is then treated as a contig.
Grouping: contigs >= --min-len, >= --min-contacts, < --max-sat satellite and with a coverage factor >= --min-cov (reads map
uniquely; poorly mappable contigs give inflated scores from a handful of contacts) are merged greedily, always the two
groups with the highest score (and >= --min-link contacts), until the best score falls below --stop. Other contigs join a
group only if the contacts are clear. Telomere-capped ends are reported, not used as a constraint: a group with more than
two may hold a fusion with internal telomere arrays (test it with junction_test.py) or two chromosomes.
End links: the same score between the terminal --end-window of contig ends; each end's best partner, the ratio to the
second best, and whether the two ends are each other's best (mutual).
17 Nov 2026 (V. crabro, a third of it satellite): a contig of >= --max-sat satellite still joins the grouping if it holds
>= --min-unique (500 kb) of non-satellite sequence, and the coverage test uses the contact rate per non-satellite base
(satellite has no uniquely mapping reads, so it dilutes the rate per base of a normal contig). Two whole V. crabro
chromosomes, single contigs of 65-69% satellite with 3.4-4.2 Mb of unique sequence, had been left unplaced. The median
rate stays that of the contigs under --max-sat, so other contigs' eligibility and all contact scores are unchanged.
Usage: python3 hic_grouping.py mapped.pairs.gz contigs.genome [--agp yahs.agp] [--telomeres t.bed] [--satellite s.bed]
       [--oldchr contigs.oldchr.bed] [--cuts junctions.cuts.tsv] [--prefix grouping]
Output: <prefix>.groups.tsv, .contigs.tsv, .merges.tsv, .end_links.tsv, .yahs_joins.tsv (with --agp), .groups.bed
"""
import sys, gzip, argparse, collections, statistics, bisect
ap = argparse.ArgumentParser(); ap.add_argument("pairs"); ap.add_argument("lengths")
ap.add_argument("--agp"); ap.add_argument("--telomeres"); ap.add_argument("--satellite"); ap.add_argument("--oldchr")
ap.add_argument("--min-len", type=int, default=100000); ap.add_argument("--min-contacts", type=int, default=200)
ap.add_argument("--max-sat", type=float, default=0.5); ap.add_argument("--stop", type=float, default=3.0)
ap.add_argument("--end-window", type=int, default=250000); ap.add_argument("--prefix", default="grouping")
ap.add_argument("--cuts"); ap.add_argument("--min-cov", type=float, default=0.3); ap.add_argument("--min-link", type=int, default=20)
ap.add_argument("--min-unique", type=int, default=500000, help="non-satellite bp that lets a satellite-rich contig join the grouping")
a = ap.parse_args()
clen = {l.split()[0]: int(l.split()[1]) for l in open(a.lengths) if l.strip()}
cuts = collections.defaultdict(set)
if a.cuts:
    for l in open(a.cuts):
        f = l.split()
        if len(f) > 1 and f[0] in clen and 0 < int(f[1]) < clen[f[0]]: cuts[f[0]].add(int(f[1]))
# pieces: a contig without cuts keeps its name; pieces of a cut contig are named contig:start-end (1-based)
length, span, bounds, pname = {}, {}, {}, {}
for c, L in clen.items():
    b = bounds[c] = [0] + sorted(cuts[c]) + [L]
    pname[c] = [c if len(b) == 2 else f"{c}:{s+1}-{e}" for s, e in zip(b, b[1:])]
    for u, s, e in zip(pname[c], b, b[1:]): length[u] = e - s; span[u] = (c, s, e)
def unit(c, p):  # piece holding 1-based position p, and the position within it
    b = bounds[c]
    if len(b) == 2: return c, p
    i = min(max(bisect.bisect_left(b, p) - 1, 0), len(b) - 2)
    return pname[c][i], p - b[i]
def split(c, s, e):  # (piece, overlap bp) for a 0-based interval on contig c
    for u, ps, pe in zip(pname[c], bounds[c], bounds[c][1:]):
        if min(e, pe) > max(s, ps): yield u, min(e, pe) - max(s, ps)
end_unit = lambda c, side: pname[c][0] if side == "L" else pname[c][-1]
W = a.end_window
win = lambda c: min(W, length[c] / 2)
def end_of(c, p):
    return (c, "L") if p <= win(c) else (c, "R") if p > length[c] - win(c) else None
# contacts within contigs (coverage), between contigs, and between contig ends
intra, n, en = collections.Counter(), collections.Counter(), collections.Counter()
op = gzip.open if a.pairs.endswith(".gz") else open
ix = (1, 2, 3, 4, 7)
with op(a.pairs, "rt") as fh:
    for line in fh:
        if line[0] == "#":
            if line.startswith("#columns:"):
                cols = line.split()[1:]; ix = tuple(cols.index(x) for x in ("chrom1", "pos1", "chrom2", "pos2", "pair_type"))
            continue
        f = line.rstrip("\n").split("\t")
        if f[ix[4]] not in ("UU", "UR", "RU") or f[ix[0]] not in clen or f[ix[2]] not in clen: continue
        (c1, q1), (c2, q2) = unit(f[ix[0]], int(f[ix[1]])), unit(f[ix[2]], int(f[ix[3]]))
        if c1 == c2: intra[c1] += 1; continue
        n[(c1, c2) if c1 < c2 else (c2, c1)] += 1
        e1, e2 = end_of(c1, q1), end_of(c2, q2)
        if e1 and e2: en[(e1, e2) if e1 < e2 else (e2, e1)] += 1
T = collections.Counter()
for (x, y), k in n.items(): T[x] += k; T[y] += k
# annotations
sat, capped, old = collections.Counter(), set(), collections.defaultdict(collections.Counter)
if a.satellite:
    for l in open(a.satellite):
        f = l.split("\t")
        if f[0] in clen:
            for u, ov in split(f[0], int(f[1]), int(f[2])): sat[u] += ov
if a.telomeres:
    for l in open(a.telomeres):
        f = l.rstrip("\n").split("\t")
        if f[0] in clen and (f[3], f[5]) in (("left_end", "-"), ("right_end", "+")):
            side = "L" if f[3] == "left_end" else "R"; capped.add((end_unit(f[0], side), side))
if a.oldchr:
    for l in open(a.oldchr):
        f = l.split("\t")
        if f[0] in clen:
            for u, ov in split(f[0], int(f[1]), int(f[2])): old[u][f[3]] += ov
oldlab = lambda c: old[c].most_common(1)[0][0] if old[c] else "-"
satf = lambda c: sat[c] / length[c]
scaf = collections.defaultdict(list); agp = collections.defaultdict(list)
if a.agp:
    for l in open(a.agp):
        f = l.rstrip("\n").split("\t")
        if l.startswith("#") or len(f) < 9 or f[4] != "W": continue
        if f[5] in clen:
            for u in pname[f[5]]: scaf[u].append(f[0])
            agp[f[0]].append((f[5], f[8]))
# coverage factors and the trans background
base = [c for c in length if length[c] >= a.min_len and T[c] >= a.min_contacts and satf(c) < a.max_sat]
cand = [c for c in length if length[c] >= a.min_len and T[c] >= a.min_contacts
        and (satf(c) < a.max_sat or length[c] - sat[c] >= a.min_unique)]
rate = {c: (2 * intra[c] + T[c]) / length[c] for c in length}
med = statistics.median(rate[c] for c in base) if base else 1
fac = {c: max(rate[c] / med, 0.05) for c in length}
ufac = {c: (2 * intra[c] + T[c]) / max(length[c] - sat[c], 1000) / med for c in length}   # per non-satellite base
core = sorted(c for c in cand if ufac[c] >= a.min_cov)
lowcov = [c for c in cand if ufac[c] < a.min_cov]
satrich = [c for c in core if satf(c) >= a.max_sat]
if satrich: print(f"satellite-rich contigs in the grouping (>= {a.min_unique // 1000} kb not satellite): "
                  + ", ".join(f"{c} ({length[c] / 1e6:.1f} Mb, {100 * satf(c):.0f}% satellite)" for c in satrich))
cs = set(core)
A = lambda c: length[c] * fac[c]
bgc = [c for c in core if length[c] >= 500000]
bg = statistics.median(n.get((x, y), 0) / (A(x) * A(y)) for i, x in enumerate(bgc) for y in bgc[i + 1:]) if len(bgc) > 2 else 0
if not bg: sys.exit("no trans background: too few contigs >= 500 kb or no contacts between them")
# greedy grouping of the core contigs
C = collections.defaultdict(collections.Counter)
for (x, y), k in n.items():
    if x in cs and y in cs: C[x][y] += k; C[y][x] += k
Ag = {c: A(c) for c in core}
grp = {c: [c] for c in core}
merges, snap, at, TH = [], None, {}, (2, 3, 5, 10)
while len(grp) > 1:
    best = None
    for x in grp:
        for y, k in C[x].items():
            if x < y and k >= a.min_link:
                s = k / (bg * Ag[x] * Ag[y])
                if best is None or s > best[0]: best = (s, x, y, k)
    if best is None: break
    s, x, y, k = best
    for t in TH:
        if t not in at and s < t: at[t] = len(grp)
    if snap is None and s < a.stop: snap = {g: list(m) for g, m in grp.items()}
    merges.append((len(grp) - 1, s, k, x, y))
    grp[x] += grp.pop(y); Ag[x] += Ag.pop(y)
    for z, kz in C.pop(y).items():
        if z != x: C[x][z] += kz; C[z][x] += kz
        del C[z][y]
    C[x].pop(x, None)
if snap is None: snap = {g: list(m) for g, m in grp.items()}
for t in TH: at.setdefault(t, len(grp))
# groups named G01.. by size; score of every contig against every group (its own group without itself)
groups = sorted(snap.values(), key=lambda m: -sum(length[c] for c in m))
gid = {c: f"G{i+1:02d}" for i, m in enumerate(groups) for c in m}
gA = collections.Counter()
for c in core: gA[gid[c]] += A(c)
by_c = collections.defaultdict(list)
for (x, y), k in n.items(): by_c[x].append((y, k)); by_c[y].append((x, k))
def to_groups(c):
    m = collections.Counter()
    for y, k in by_c[c]:
        if y in gid: m[gid[y]] += k
    own = gid.get(c)
    sc = {g: k / (bg * A(c) * max(gA[g] - (A(c) if g == own else 0), 1)) for g, k in m.items()}
    return sorted(sc.items(), key=lambda kv: -kv[1]), m
status, conf = {}, {}
for c in length:
    ranked, m = to_groups(c)
    b1 = ranked[0] if ranked else ("-", 0.0); b2 = ranked[1] if len(ranked) > 1 else ("-", 0.0)
    conf[c] = (b1, b2, m.get(b1[0], 0))
    if c in gid: status[c] = "grouped"
    elif ranked and m[b1[0]] >= 50 and b1[1] >= a.stop and b1[1] >= 2 * b2[1]: status[c] = "assigned"
    else: status[c] = "unassigned"
member = collections.defaultdict(list)
for c in length:
    g = gid.get(c) or (conf[c][0][0] if status[c] == "assigned" else None)
    if g: member[g].append(c)
grp_of = lambda c: gid.get(c) or (conf[c][0][0] + "*" if status.get(c) == "assigned" else "-")
# score between every two groups (core contigs only); a low score to the nearest group means a clean separation
GG = collections.Counter()
for (x, y), k in n.items():
    if x in gid and y in gid and gid[x] != gid[y]: GG[tuple(sorted((gid[x], gid[y])))] += k
gsc = {gg: k / (bg * gA[gg[0]] * gA[gg[1]]) for gg, k in GG.items()}
near = {}
for (g1, g2), s in gsc.items():
    for g, o in ((g1, g2), (g2, g1)):
        if s > near.get(g, ("-", 0.0))[1]: near[g] = (o, s)
# end links, on the same scale
eA = lambda e: win(e[0]) * fac[e[0]]
part = collections.defaultdict(list)
for (e1, e2), k in en.items():
    if k >= 10:
        s = k / (bg * eA(e1) * eA(e2)); part[e1].append((s, k, e2)); part[e2].append((s, k, e1))
for e in part: part[e].sort(reverse=True)
bestp = {e: p[0][2] for e, p in part.items()}
en_name = lambda e: f"{e[0]}:{e[1]}{'(T)' if e in capped else ''}"
def link(e1, e2):
    k = en.get((e1, e2) if e1 < e2 else (e2, e1), 0)
    return k, k / (bg * eA(e1) * eA(e2))
# ---- outputs
P = a.prefix
with open(f"{P}.merges.tsv", "w") as fh:
    fh.write("groups_after\tscore\tcontacts\tmerged_a\tmerged_b\n")
    for g, s, k, x, y in merges: fh.write(f"{g}\t{s:.2f}\t{k}\t{x}\t{y}\n")
rows = []
with open(f"{P}.groups.tsv", "w") as fh, open(f"{P}.groups.bed", "w") as bed:
    fh.write("group\tMb\tcontigs_grouped\tcontigs_assigned\tcapped_ends\tnearest_group\tscore_to_nearest\told_chromosomes(Mb)\tyahs_scaffolds\tcontigs\n")
    for i, m in enumerate(groups):
        g = f"G{i+1:02d}"; mem = sorted(member[g], key=lambda c: -length[c])
        mb = sum(length[c] for c in mem) / 1e6; cap = sum((c, s) in capped for c in mem for s in "LR")
        ob = collections.Counter()
        for c in mem: ob[oldlab(c)] += length[c]
        olds = " ".join(f"{o}({v/1e6:.1f})" for o, v in ob.most_common() if v >= 100000)
        ys = " ".join(sorted({s for c in mem for s in scaf.get(c, [])}))
        ng, ns = near.get(g, ("-", 0.0))
        fh.write(f"{g}\t{mb:.2f}\t{len(m)}\t{len(mem) - len(m)}\t{cap}\t{ng}\t{ns:.1f}\t{olds}\t{ys}\t{' '.join(mem)}\n")
        for c in mem: bed.write(f"{span[c][0]}\t{span[c][1]}\t{span[c][2]}\t{g if c in gid else g + '*'}\t0\t+\n")
        rows.append((g, mb, cap, ob))
with open(f"{P}.contigs.tsv", "w") as fh:
    fh.write("contig\tlength_Mb\tstatus\tgroup\tscore_best\tsecond_group\tscore_second\tcontacts_to_best\tcoverage_factor"
             "\tsatellite_%\tcapped_ends\told\tyahs_scaffold\n")
    for c in sorted(length, key=lambda c: -length[c]):
        (g1, s1), (g2, s2), k = conf[c]
        fh.write(f"{c}\t{length[c]/1e6:.3f}\t{status[c]}\t{gid.get(c, g1 if status[c] == 'assigned' else '-')}\t{s1:.1f}\t{g2}\t{s2:.1f}\t{k}"
                 f"\t{fac[c]:.2f}\t{100*satf(c):.0f}\t{''.join(s for s in 'LR' if (c, s) in capped)}\t{oldlab(c)}\t{','.join(scaf.get(c, []))}\n")
nsup = 0
with open(f"{P}.end_links.tsv", "w") as fh:
    fh.write("end\tcontig_Mb\tgroup\tbest_partner\tpartner_group\tcontacts\tscore\tsecond_partner\tscore_second\tratio\tmutual\tclear_join\n")
    for e in sorted(part, key=lambda e: (grp_of(e[0]), -length[e[0]], e[1])):
        if length[e[0]] < a.min_len: continue
        s1, k1, p1 = part[e][0]; s2, _, p2 = part[e][1] if len(part[e]) > 1 else (0.0, 0, None)
        mutual = bestp.get(p1) == e
        clear = (mutual and s1 >= a.stop and s1 >= 2 * s2 and e not in capped and p1 not in capped
                 and grp_of(e[0]).rstrip("*") == grp_of(p1[0]).rstrip("*") != "-")
        nsup += clear and e < p1
        fh.write(f"{en_name(e)}\t{length[e[0]]/1e6:.2f}\t{grp_of(e[0])}\t{en_name(p1)}\t{grp_of(p1[0])}\t{k1}\t{s1:.1f}"
                 f"\t{en_name(p2) if p2 else '-'}\t{s2:.1f}\t{s1 / s2 if s2 else float('inf'):.1f}\t{'yes' if mutual else ''}\t{'yes' if clear else ''}\n")
yj = ys = yx = 0
if a.agp:
    with open(f"{P}.yahs_joins.tsv", "w") as fh:
        fh.write("scaffold\tend_a\tend_b\tgroup_a\tgroup_b\tcontacts\tscore\tmutual_best\n")
        for s, items in agp.items():
            for (c1, o1), (c2, o2) in zip(items, items[1:]):
                s1, s2 = "R" if o1 == "+" else "L", "L" if o2 == "+" else "R"
                e1, e2 = (end_unit(c1, s1), s1), (end_unit(c2, s2), s2); c1, c2 = e1[0], e2[0]
                k, sc = link(e1, e2); mutual = bestp.get(e1) == e2 and bestp.get(e2) == e1
                same = grp_of(c1).rstrip("*") == grp_of(c2).rstrip("*") != "-"
                yj += 1; ys += same; yx += mutual
                fh.write(f"{s}\t{en_name(e1)}\t{en_name(e2)}\t{grp_of(c1)}\t{grp_of(c2)}\t{k}\t{sc:.1f}\t{'yes' if mutual else ''}\n")
# ---- summary
big = [r for r in rows if r[1] >= 1]
print(f"cuts applied: {sum(len(v) for v in cuts.values())} in {len(cuts)} contigs")
print(f"core contigs: {len(core)} ({sum(length[c] for c in core)/1e6:.1f} Mb); left out for low unique coverage "
      f"(factor < {a.min_cov:g}): {len(lowcov)} ({sum(length[c] for c in lowcov)/1e6:.1f} Mb); trans background from {len(bgc)} contigs >= 500 kb")
print(f"groups at score stop {a.stop:g}: {len(groups)}, of which >= 1 Mb: {len(big)} ({sum(r[1] for r in big):.1f} Mb incl. assigned contigs)")
print("groups if merging stops at score " + " / ".join(map(str, TH)) + ": " + " / ".join(str(at[t]) for t in TH))
print("closest pairs of groups (score; about 1 = different chromosomes): "
      + ", ".join(f"{g1}-{g2} {s:.1f}" for (g1, g2), s in sorted(gsc.items(), key=lambda kv: -kv[1])[:5]))
print(f"contigs assigned afterwards: {sum(s == 'assigned' for s in status.values())}; unassigned: "
      f"{sum(s == 'unassigned' for s in status.values())} ({sum(length[c] for c in length if status[c] == 'unassigned')/1e6:.1f} Mb)")
print("groups with more than 2 telomere-capped ends (fusion with internal telomere arrays, or two chromosomes; test the joins): "
      + (", ".join(f"{g} ({cap})" for g, mb, cap, ob in rows if cap > 2) or "none"))
print("groups holding >= 1 Mb of two or more old chromosomes: "
      + (", ".join(f"{g}: " + " ".join(f"{o}({v/1e6:.1f})" for o, v in ob.most_common() if v >= 1e6 and o != "-")
                   for g, mb, cap, ob in rows if sum(v >= 1e6 and o != "-" for o, v in ob.items()) > 1) or "none"))
splits = collections.defaultdict(collections.Counter)
for g, mb, cap, ob in rows:
    for o, v in ob.items():
        if o not in ("-", "old_unplaced") and v >= 1e6: splits[o][g] += v   # lab labels old1...; DToL: accessions
print("old chromosomes split >= 1 Mb across two or more groups: "
      + (", ".join(f"{o}: " + " ".join(f"{g}({v/1e6:.1f})" for g, v in gs.most_common()) for o, gs in sorted(splits.items()) if len(gs) > 1) or "none"))
print(f"clear joins (mutual-best end links in one group, uncapped ends, score >= {a.stop:g}, ratio >= 2): {nsup}")
if a.agp: print(f"YaHS joins: {yj}; both contigs in the same group: {ys}; mutual-best end link: {yx}")
