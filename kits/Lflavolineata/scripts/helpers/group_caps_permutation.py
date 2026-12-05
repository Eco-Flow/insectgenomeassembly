"""Permutation test: does the telomere-blind Hi-C grouping give exactly two capped ends per group more often than chance?
Caps (outward telomere arrays at contig ends) are shuffled among all contig ends carried by grouped pieces. The grouping
never uses telomeres, so this is the check of the layout rules that does not depend on them.
Usage: python3 group_caps_permutation.py 06b_grouping/grouping.groups.bed 06_tracks/contigs.telomeres.bed 04_omnic/contigs.genome"""
import sys, random, collections
grp_bed, tel_bed, genome = sys.argv[1:4]
L = {l.split()[0]: int(l.split()[1]) for l in open(genome) if l.strip()}
caps = set()
for l in open(tel_bed):
    f = l.rstrip("\n").split("\t")
    if (f[3], f[5]) in (("left_end", "-"), ("right_end", "+")): caps.add((f[0], f[3][0].upper()))
ends = []                                   # (group, contig end) for every contig end that a grouped piece carries
for l in open(grp_bed):
    c, s, e, g = l.split()[:4]; g = g.rstrip("*"); s, e = int(s), int(e)
    if s == 0: ends.append((g, (c, "L")))
    if e == L[c]: ends.append((g, (c, "R")))
groups = sorted({g for g, _ in ends} | {l.split()[3].rstrip("*") for l in open(grp_bed)})
def tally(flags):
    n = collections.Counter()
    for (g, _), f in zip(ends, flags): n[g] += f
    k = collections.Counter(min(n[g], 3) for g in groups)
    return k
obs_flags = [int(e in caps) for _, e in ends]
obs = tally(obs_flags); ncap = sum(obs_flags)
print(f"groups {len(groups)}, contig ends in groups {len(ends)}, capped {ncap}")
print("observed groups with 0/1/2/3+ caps:", [obs[i] for i in range(4)])
random.seed(1); N = 10000; ge = 0; sims = collections.defaultdict(list)
for _ in range(N):
    f = obs_flags[:]; random.shuffle(f); k = tally(f)
    for i in range(4): sims[i].append(k[i])
    ge += k[2] >= obs[2]
for i in range(4):
    v = sorted(sims[i]); print(f"  {i if i<3 else '3+'} caps: expected median {v[N//2]} (95% range {v[int(.025*N)]}-{v[int(.975*N)]})")
print(f"P(>= {obs[2]} groups with exactly two caps) = {(ge+1)/(N+1):.4g} ({N} shuffles)")
