"""AxB contact profile against dT = distance of bin i from A's tested end + distance of bin j from B's tested end.
Decreasing with dT -> tested (capped) ends closest; increasing -> other ends closest; flat -> neither.
Reports coverage-normalised (VC) and raw contacts per bin pair in 1-Mb dT classes; a raw-only decrease is a coverage effect.
Usage: python3 pair_profile.py pair_heatmaps.counts.tsv.gz pair_heatmaps.corners.tsv"""
import gzip, sys, collections, statistics
counts, corners = sys.argv[1], sys.argv[2]
B = 50000; cnt = {}; cov = {}
for l in gzip.open(counts, "rt"):
    if l.startswith("# bin"): B = int(l.split()[2]); continue
    if l.startswith("# coverage"):
        _, _, c, v = l.split(); cov[c] = list(map(int, v.split(","))); continue
    if l.startswith(("#", "contig1")): continue
    c1, b1, c2, b2, n = l.split(); cnt[(c1, int(b1), c2, int(b2))] = int(n)
allc = [x for c in cov for x in cov[c] if x > 0]; med = statistics.median(allc)
print("panel\tdT_Mb:  " + "  ".join(f"{d:>9}" for d in ("0-1", "1-2", "2-3", "3-4", "4-5", "5-6", "6+")) + "   slope_sign(VC)  slope_sign(raw)  | low-cov bins in 1Mb at end: A_T A_O B_T B_O")
for l in open(corners):
    f = l.rstrip("\n").split("\t")
    if f[0] == "panel": continue
    lab, ca, ea, cb, eb = f[0], f[2], f[3], f[4], f[5]
    na, nb = len(cov[ca]), len(cov[cb])
    da = (lambda i: (na - 1 - i)) if ea == "R" else (lambda i: i)      # bins from A's tested end
    db = (lambda j: j) if eb == "L" else (lambda j: (nb - 1 - j))
    vc = collections.defaultdict(list); raw = collections.defaultdict(list)
    for i in range(na):
        if cov[ca][i] < 0.25 * med: continue
        for j in range(nb):
            if cov[cb][j] < 0.25 * med: continue
            k = (ca, i, cb, j) if (ca, i) <= (cb, j) else (cb, j, ca, i)
            n = cnt.get(k, 0); d = min(int((da(i) + db(j)) * B / 1e6), 6)
            vc[d].append(n / (cov[ca][i] * cov[cb][j]) * med * med); raw[d].append(n)
    mv = [statistics.mean(vc[d]) if vc[d] else float("nan") for d in range(7)]
    mr = [statistics.mean(raw[d]) if raw[d] else float("nan") for d in range(7)]
    ok = [(d, v, r) for d, v, r in zip(range(7), mv, mr) if v == v]
    sgn = lambda xs: "down(T)" if xs[0] > 1.3 * xs[-1] else "up(O)" if xs[-1] > 1.3 * xs[0] else "flat"
    low = lambda c, fromleft: sum(x < 0.25 * med for x in (cov[c][:20] if fromleft else cov[c][-20:]))
    lowAT, lowAO = low(ca, ea == "L"), low(ca, ea != "L"); lowBT, lowBO = low(cb, eb == "L"), low(cb, eb != "L")
    print(f"{ca[-4:]}{ea}|{cb[-4:]}{eb} {f[1][:4]:>5}  VC  " + "  ".join(f"{v:9.2f}" for v in mv) + f"   {sgn([x[1] for x in ok]):>10}")
    print(f"{'':16} raw " + "  ".join(f"{v:9.2f}" for v in mr) + f"   {'':>10}  {sgn([x[2] for x in ok]):>10}       {lowAT:>3} {lowAO:>3} {lowBT:>3} {lowBO:>3}")
