"""Per Hi-C group: pieces, size, telomere caps (contig ends with an outward array), and satellite at piece ends.
A group with two caps is a candidate complete chromosome; one cap, an end still missing; more than two, two chromosomes.
Usage: python3 group_caps.py grouping.groups.bed contigs.telomeres.bed contigs.satellite.bed contigs.genome yahs_scaffolds_final.agp"""
import sys, collections
grp_bed, tel_bed, sat_bed, genome, agp = sys.argv[1:6]
L = {l.split()[0]: int(l.split()[1]) for l in open(genome) if l.strip()}
caps = set()
for l in open(tel_bed):
    f = l.rstrip("\n").split("\t")
    if (f[3], f[5]) in (("left_end", "-"), ("right_end", "+")): caps.add((f[0], f[3][0].upper()))
sat = collections.defaultdict(list)
for l in open(sat_bed):
    f = l.split(); sat[f[0]].append((int(f[1]), int(f[2])))
scf = {}
for l in open(agp):
    f = l.split("\t")
    if f[4] == "W": scf.setdefault(f[5], []).append(f[0].replace("scaffold_", "scf"))
G = collections.defaultdict(list)
for l in open(grp_bed):
    f = l.split(); G[f[3].rstrip("*")].append((f[0], int(f[1]), int(f[2]), f[3].endswith("*")))
def satend(c, lo, hi):
    return sum(max(0, min(e, hi) - max(s, lo)) for s, e in sat[c]) >= 50000
rows = []
for g, ps in G.items():
    bp = sum(e - s for _, s, e, _ in ps)
    nc = 0; desc = []; satends = 0
    for c, s, e, late in sorted(ps, key=lambda p: -(p[2] - p[1])):
        cl = (c, "L") in caps and s == 0; cr = (c, "R") in caps and e == L[c]
        nc += cl + cr
        sl, sr = satend(c, s, s + 200000), satend(c, e - 200000, e)
        satends += (sl and not cl) + (sr and not cr)
        if e - s >= 300000 or cl or cr:
            desc.append(f"{'T' if cl else ('s' if sl else '.')}{c.replace('h1tg000','')}{':%.1f' % (s/1e6) if s or e != L[c] else ''}{'T' if cr else ('s' if sr else '.')}"
                        f"({(e-s)/1e6:.1f}{','+'/'.join(sorted(set(scf.get(c, ['?'])))) if c in scf else ''})")
    rows.append((g, bp, nc, satends, len(ps), " ".join(desc)))
rows.sort(key=lambda r: -r[1])
cls = collections.Counter()
print("group\tMb\tcaps\tsat_ends\tpieces\tpieces >=300 kb or capped: T=cap s=satellite block (>=50 kb in 200 kb) .=neither")
for g, bp, nc, se, n, d in rows:
    if bp < 1e6: continue
    cls[min(nc, 3)] += 1
    print(f"{g}\t{bp/1e6:.1f}\t{nc}\t{se}\t{n}\t{d}")
print("groups >= 1 Mb by caps: " + ", ".join(f"{k if k < 3 else '3+'}: {v}" for k, v in sorted(cls.items())))
