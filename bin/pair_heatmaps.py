#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Hi-C contact maps of two-contig panels, so the shape of a link can be seen rather than summarised: the telomere-capped
pairs from telomere_pairs.py, with known adjacent contigs and between-chromosome telomere pairs for comparison.
Each panel puts contig A with its tested end on the right and contig B with its tested end on the left, so the tested
junction is the centre of the map (the old assembly's layout for the capped pairs). What to look for:
  direct join at the tested ends     contacts pile up in the corner at the centre and fade away from it, like the
                                     reference panels
  join at the other two ends         contacts pile up in the far corner (top right of the A x B block)
  arms lying side by side            a stripe across the A x B block (positions at equal distance from a fold point)
  ends that only meet in the nucleus a weak spot at the centre corner that fades fast, like the negT panels
The corner table gives the same four corners as numbers: mean normalised contact in a box of up to 1 Mb at each pair of
ends (T = tested end, O = the other end), for each panel, and the median over the whole A x B block. Two contigs on one
chromosome lift the whole block (and all four corners) above the between-chromosome level seen in the negT panels; ends
that only meet lift the TT corner alone.
Usage: python3 pair_heatmaps.py mapped.pairs.gz contigs.genome telomere_pairs.tsv junctions.tsv
       [--telomeres contigs.telomeres.bed] [--bin 50000] [--prefix pair_heatmaps]
Output: <prefix>.png (needs matplotlib), <prefix>.corners.tsv, <prefix>.counts.tsv.gz (binned counts, to re-plot)
"""
import gzip, argparse, collections, statistics, math
ap = argparse.ArgumentParser(); ap.add_argument("pairs"); ap.add_argument("lengths"); ap.add_argument("telomere_pairs")
ap.add_argument("junctions"); ap.add_argument("--telomeres"); ap.add_argument("--bin", type=int, default=50000)
ap.add_argument("--refs", type=int, default=3); ap.add_argument("--min-len", type=int, default=1500000)
ap.add_argument("--prefix", default="pair_heatmaps")
a = ap.parse_args()
B = a.bin
length = {l.split()[0]: int(l.split()[1]) for l in open(a.lengths) if l.strip()}
capped = set()
if a.telomeres:
    for l in open(a.telomeres):
        f = l.rstrip("\n").split("\t")
        if (f[3], f[5]) in (("left_end", "-"), ("right_end", "+")): capped.add((f[0], "L" if f[3] == "left_end" else "R"))
# panels: (label, kind, contig a, end a, contig b, end b)
panels = []; nref = 0
for l in open(a.telomere_pairs):
    f = l.rstrip("\n").split("\t")
    if f[0] not in ("capped", "reference") or "tested join" not in f[7]: continue
    if f[0] == "reference":
        if nref >= a.refs or min(length[f[1]], length[f[3]]) < a.min_len: continue
        nref += 1
    panels.append((f"{f[0]} near {f[10]}", f[0], f[1], f[2], f[3], f[4]))
negT = []
for l in open(a.junctions):
    f = l.rstrip("\n").split("\t")
    if f[1] == "negT" and f[6] not in ("NA", "") and min(length.get(f[2], 0), length.get(f[4], 0)) >= a.min_len:
        negT.append((float(f[6]), f[2], f[3], f[4], f[5]))
negT.sort()
if negT:
    for r, tag in ((negT[-1], "strongest"), (negT[len(negT) // 2], "median")):
        panels.append((f"negT {tag} near {r[0]:.2f}", "negT", r[1], r[2], r[3], r[4]))
want = {c for p in panels for c in (p[2], p[4])}
nb = {c: length[c] // B + 1 for c in want}
cov = {c: [0] * nb[c] for c in want}
cnt = collections.Counter()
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
        i1, i2 = c1 in want, c2 in want
        if not (i1 or i2): continue
        b1, b2 = int(f[ix[1]]) // B, int(f[ix[3]]) // B
        if i1: cov[c1][b1] += 1
        if i2: cov[c2][b2] += 1
        if i1 and i2:
            if (c1, b1) > (c2, b2): c1, b1, c2, b2 = c2, b2, c1, b1
            cnt[(c1, b1, c2, b2)] += 1
with gzip.open(f"{a.prefix}.counts.tsv.gz", "wt") as fh:
    fh.write(f"# bin {B}\ncontig1\tbin1\tcontig2\tbin2\tcount\n")
    for (c1, b1, c2, b2), n in sorted(cnt.items()): fh.write(f"{c1}\t{b1}\t{c2}\t{b2}\t{n}\n")
    for c in sorted(want): fh.write(f"# coverage {c} " + ",".join(map(str, cov[c])) + "\n")
allcov = [x for c in want for x in cov[c] if x > 0]
medcov = statistics.median(allcov) if allcov else 1
def matrix(p):
    """oriented bins of A (tested end last) then B (tested end first); normalised contact (count / cov_i / cov_j x med^2)"""
    _, _, ca, ea, cb, eb = p
    oa = list(range(nb[ca])) if ea == "R" else list(range(nb[ca]))[::-1]
    ob = list(range(nb[cb])) if eb == "L" else list(range(nb[cb]))[::-1]
    axis = [(ca, i) for i in oa] + [(cb, i) for i in ob]
    ok = [cov[c][i] >= 0.25 * medcov for c, i in axis]
    n = len(axis); m = [[None] * n for _ in range(n)]
    for x in range(n):
        if not ok[x]: continue
        for y in range(x, n):
            if not ok[y]: continue
            (c1, b1), (c2, b2) = axis[x], axis[y]
            k = (c1, b1, c2, b2) if (c1, b1) <= (c2, b2) else (c2, b2, c1, b1)
            v = cnt.get(k, 0) / (cov[c1][b1] * cov[c2][b2]) * medcov * medcov
            m[x][y] = m[y][x] = v
    return m, len(oa), len(ob)
def corner(m, na, nbb, at_a, at_b):
    """mean normalised contact between the box at A's end (at_a: 'T' tested end, 'O' other end) and the box at B's end"""
    k = min(1000000 // B, na // 3, nbb // 3) or 1
    ra = range(na - k, na) if at_a == "T" else range(0, k)
    rb = range(na, na + k) if at_b == "T" else range(na + nbb - k, na + nbb)
    v = [m[x][y] for x in ra for y in rb if m[x][y] is not None]
    return sum(v) / len(v) if v else float("nan")
mats = []
with open(f"{a.prefix}.corners.tsv", "w") as fh:
    fh.write("panel\tkind\tcontig_a\tend_a\tcontig_b\tend_b\tTT\tTO\tOT\tOO\tstrongest_corner\tAxB_median\twithin_contig_1Mb\n")
    for p in panels:
        m, na, nbb = matrix(p)
        cs = {k: corner(m, na, nbb, k[0], k[1]) for k in ("TT", "TO", "OT", "OO")}
        # reference level: mean contact between bins 1 Mb apart inside A and inside B
        d = 1000000 // B
        w = [m[x][x + d] for x in range(na - d) if m[x][x + d] is not None] + \
            [m[x][x + d] for x in range(na, na + nbb - d) if m[x][x + d] is not None]
        wm = sum(w) / len(w) if w else float("nan")
        top = max(cs, key=lambda k: -1 if math.isnan(cs[k]) else cs[k])
        blk = [m[x][y] for x in range(na) for y in range(na, na + nbb) if m[x][y] is not None]
        bm = statistics.median(blk) if blk else float("nan")
        fh.write(f"{p[0]}\t{p[1]}\t{p[2]}\t{p[3]}\t{p[4]}\t{p[5]}\t" + "\t".join(f"{cs[k]:.3g}" for k in ("TT", "TO", "OT", "OO"))
                 + f"\t{top}\t{bm:.3g}\t{wm:.3g}\n")
        mats.append((p, m, na, nbb, cs, wm))
print(f"{len(panels)} panels ({sum(p[1] == 'capped' for p in panels)} capped pairs, {nref} references, "
      f"{sum(p[1] == 'negT' for p in panels)} negT); corners in {a.prefix}.corners.tsv")
if not mats: print("no panels to draw: no PNG"); raise SystemExit
try:
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
except ImportError:
    print("matplotlib not available: no PNG (re-plot from the counts file)"); raise SystemExit
vals = sorted(v for _, m, *_ in mats for row in m for v in row if v)
lo, hi = vals[int(0.02 * len(vals))], vals[int(0.995 * len(vals)) - 1]
ncol = 4; nrow = math.ceil(len(mats) / ncol)
fig, axs = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 4.4 * nrow), squeeze=False)
short = lambda c: c.replace("h1tg000", "")
for ax, (p, m, na, nbb, cs, wm) in zip(axs.flat, mats):
    lab, kind, ca, ea, cb, eb = p
    z = [[v if v else float("nan") for v in row] for row in m]
    ax.imshow(z, cmap="YlOrRd", norm=LogNorm(vmin=lo, vmax=hi), interpolation="nearest")
    ax.axhline(na - 0.5, color="k", lw=0.6); ax.axvline(na - 0.5, color="k", lw=0.6)
    ta = "(T)" if (ca, ea) in capped else ""; tb = "(T)" if (cb, eb) in capped else ""
    oa = "R" if ea == "L" else "L"; ob = "R" if eb == "L" else "L"
    ax.set_xticks([0, na - 0.5, na + nbb - 1])
    ax.set_xticklabels([f"{short(ca)} {oa}", "|", f"{short(cb)} {ob}"], fontsize=7)
    ax.set_yticks([])
    ax.set_title(f"{short(ca)} {ea}{ta} | {short(cb)} {eb}{tb}\n{lab}; TT {cs['TT']:.2g} OO {cs['OO']:.2g} (1 Mb in-contig {wm:.2g})",
                 fontsize=8)
for ax in list(axs.flat)[len(mats):]: ax.axis("off")
fig.suptitle(f"Omni-C contacts, {B // 1000}-kb bins, coverage-normalised; tested ends meet at the centre lines", fontsize=10)
fig.tight_layout(); fig.savefig(f"{a.prefix}.png", dpi=110)
print(f"wrote {a.prefix}.png")
