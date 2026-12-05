"""Is there a pericentromere? Ontano et al. (2026, BMC Genomics 27:228) call the long stretches of short, AT-rich tandem
repeat (6 or 9 bp, (AAT)n-like) next to the centromeric satellite of Vespa "pericentric". This asks whether B. juncea has
the same around its 296-bp satellite, against a background (the paper has none): the same repeat across all chromosomes.
Input: the full TRF run of step 6 on the hap1 contigs (all periods <= 2000 bp; columns 1-14 are enough), lifted onto the
final sequences through the AGP (the two hap2 pieces of step 7 have no TRF data). Overlapping TRF hits are merged within
a class, so no base counts twice in one class, and bases inside the 296-bp satellite are left out of every class.
Classes by consensus length: micro 1-2 bp; short 3-12 bp, split into short AT-rich (A+T >= 75%) and short other;
13-2000 bp without the satellite periods; sat296 = the step 6 satellite track (satellite blocks: merged within 10 kb,
>= 50 kb).
Outputs (<out>.):
  edges.tsv      each class in distance bins from the edges of satellite blocks, as % of the non-satellite bp in the
                 bin and as fold over the same class across all chromosomes (chromosomes, and unlocalized + unplaced)
  edge_list.tsv  one row per block edge in the chromosomes: short AT-rich % within 10, 50 and 200 kb, and whether a
                 contig join is within 10 kb of the edge
  motifs.tsv     short motifs (3-12 bp; one name whatever the rotation or strand): bp within 100 kb of a block edge and
                 elsewhere on the chromosomes, and the fold. Motifs with >= 10 kb near the edges at >= 10-fold are the
                 "satellite-flank motifs" (chosen by that rule, not by hand)
  runs.tsv       runs of short AT-rich repeat and of the satellite-flank motifs in the chromosomes (10-kb windows >= 30%
                 covered, merged, >= 20 kb) with the main motifs and the distance to the nearest satellite block and end
  windows.tsv    50-kb windows of the chromosomes: % sat296, % of each class and of the satellite-flank motifs
  chromosomes.png/.pdf, edges.png/.pdf; the summary (stdout) gives the satellite-flank motifs and where their runs are
Usage: python3 pericentromere_profile.py contigs.trf.cols.txt.gz Bjuncea_v2.agp contigs.satellite.bed [--out prefix]
"""
import argparse, bisect, collections, gzip, re
ap = argparse.ArgumentParser(); ap.add_argument("trf"); ap.add_argument("agp"); ap.add_argument("satellite")
ap.add_argument("--out", default="pericentromere"); a = ap.parse_args()
MIN_SAT, AT_MIN, NEAR, WIN, RUN_WIN, RUN_COVER, RUN_MIN = 50000, 75, 100000, 50000, 10000, 0.30, 20000
FLANK_BP, FLANK_FOLD = 10000, 10
BINS = [0, 5, 10, 25, 50, 100, 200, 500, 1000]                 # kb from a satellite block edge
CLASSES = ["short AT-rich (3-12 bp)", "short other (3-12 bp)", "micro (1-2 bp)", "13-2000 bp"]
SAT_P = lambda p: 285 <= p <= 305 or 580 <= p <= 600 or 870 <= p <= 900
comp = str.maketrans("ACGT", "TGCA")

def primitive(m):
    for d in range(1, len(m)):
        if len(m) % d == 0 and m == m[:d] * (len(m) // d): return m[:d]
    return m
def canon(m):
    m = primitive(m.upper()); r = m.translate(comp)[::-1]
    return min(s[i:] + s[:i] for s in (m, r) for i in range(len(s)))
def merge(iv, gap=0):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + gap: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out
def subtract(iv, cut):                                         # both merged
    out, j = [], 0
    for s, e in iv:
        while j < len(cut) and cut[j][1] <= s: j += 1
        k = j
        while k < len(cut) and cut[k][0] < e:
            if cut[k][0] > s: out.append([s, cut[k][0]])
            s = max(s, cut[k][1]); k += 1
        if s < e: out.append([s, e])
    return out
class Track:                                                   # bp of merged intervals inside any window, fast
    def __init__(self, iv):
        self.iv = iv; self.st = [s for s, _ in iv]; self.cum = [0]
        for s, e in iv: self.cum.append(self.cum[-1] + e - s)
    def bp(self, x, y):
        if x >= y or not self.iv: return 0
        i, j = max(0, bisect.bisect_right(self.st, x) - 1), bisect.bisect_left(self.st, y)
        if j == 0: return 0
        s, e = self.iv[i]; t = self.cum[j] - self.cum[i] - max(0, min(e, x) - s)
        s, e = self.iv[j - 1]; return t - max(0, e - max(s, y))

# AGP: where each contig piece sits; component boundaries = contig joins
comps, olen, joins = collections.defaultdict(list), {}, collections.defaultdict(set)
for line in open(a.agp):
    if line.startswith("#"): continue
    f = line.rstrip("\n").split("\t"); olen[f[0]] = max(olen.get(f[0], 0), int(f[2]))
    if f[4] == "W":
        comps[f[5]].append((int(f[6]) - 1, int(f[7]), f[0], int(f[1]) - 1, f[8])); joins[f[0]].update((int(f[1]) - 1, int(f[2])))
for o in joins: joins[o] = sorted(x for x in joins[o] if 0 < x < olen[o])
def lift(c, s, e):
    for cs, ce, o, os_, st in comps.get(c, ()):
        x, y = max(s, cs), min(e, ce)
        if x < y: yield (o, os_ + x - cs, os_ + y - cs) if st == "+" else (o, os_ + ce - y, os_ + ce - x)
chroms = sorted((o for o in olen if re.fullmatch(r"chr\d+", o)), key=lambda o: int(o[3:]))
others = [o for o in olen if o not in chroms]

sat = collections.defaultdict(list)
for line in open(a.satellite):
    f = line.split(); sat_iv = [x for x in lift(f[0], int(f[1]), int(f[2]))]
    for o, x, y in sat_iv: sat[o].append((x, y))
satm = {o: merge(sat[o]) for o in olen}
blocks = {o: [b for b in merge(sat[o], 10000) if b[1] - b[0] >= MIN_SAT] for o in olen}

raw, motif_iv, motif_at = {k: collections.defaultdict(list) for k in CLASSES}, collections.defaultdict(lambda: collections.defaultdict(list)), collections.defaultdict(list)
c = None
with gzip.open(a.trf, "rt") as fh:
    for line in fh:
        if line.startswith("@"): c = line[1:].strip(); continue
        f = line.split()
        if len(f) < 14: continue
        s, e, p, n, at = int(f[0]) - 1, int(f[1]), int(f[2]), int(f[4]), int(f[8]) + int(f[11])
        if n <= 2: k = CLASSES[2]
        elif n <= 12: k = CLASSES[0] if at >= AT_MIN else CLASSES[1]
        elif SAT_P(p) or SAT_P(n): continue
        else: k = CLASSES[3]
        for o, x, y in lift(c, s, e):
            raw[k][o].append((x, y))
            if 3 <= n <= 12: m = canon(f[13]); motif_iv[m][o].append((x, y)); motif_at[m].append(at)
tracks = {k: {o: Track(subtract(merge(raw[k][o]), satm[o])) for o in olen} for k in CLASSES}
sat_t = {o: Track(satm[o]) for o in olen}
motif_t = {m: {o: Track(subtract(merge(iv), satm[o])) for o, iv in by.items()} for m, by in motif_iv.items()}
def main_motifs(o, x, y, n=3):
    mm = collections.Counter({m: t[o].bp(x, y) for m, t in motif_t.items() if o in t})
    return ",".join(f"{m}:{v / 1e3:.1f}kb" for m, v in mm.most_common(n) if v) or "-"
nonsat = lambda o, x, y: (y - x) - sat_t[o].bp(x, y)

def background(objs):
    d = sum(nonsat(o, 0, olen[o]) for o in objs)
    return {k: 100 * sum(tracks[k][o].bp(0, olen[o]) for o in objs) / d for k in CLASSES}, d
bg, bg_bp = background(chroms)

def flank(o, b, side, d0, d1):                                 # window d0-d1 kb outside a block edge, clipped
    L = olen[o]
    return (max(0, b[0] - d1 * 1000), max(0, b[0] - d0 * 1000)) if side == "left" else (min(L, b[1] + d0 * 1000), min(L, b[1] + d1 * 1000))

# 1. classes against distance from the satellite block edges
with open(f"{a.out}.edges.tsv", "w") as out:
    out.write("set\tdistance_kb\tedges\tnon_satellite_kb\t" + "\t".join(f"{k} %\t{k} fold" for k in CLASSES) + "\n")
    for name, objs in (("chromosomes", chroms), ("unlocalized+unplaced", others)):
        for d0, d1 in zip(BINS, BINS[1:]):
            num, den, n = collections.Counter(), 0, 0
            for o in objs:
                for b in blocks[o]:
                    for side in ("left", "right"):
                        x, y = flank(o, b, side, d0, d1)
                        if y <= x: continue
                        n += 1; den += nonsat(o, x, y)
                        for k in CLASSES: num[k] += tracks[k][o].bp(x, y)
            if den: out.write(f"{name}\t{d0}-{d1}\t{n}\t{den / 1e3:.0f}\t" + "\t".join(
                f"{100 * num[k] / den:.2f}\t{100 * num[k] / den / bg[k]:.2f}" for k in CLASSES) + "\n")
        out.write(f"{name}\tall (background)\t-\t{background(objs)[1] / 1e3:.0f}\t" + "\t".join(
            f"{background(objs)[0][k]:.2f}\t{background(objs)[0][k] / bg[k]:.2f}" for k in CLASSES) + "\n")

# 2. each block edge in the chromosomes
SAT_K = CLASSES[0]
pct = lambda k, o, x, y: f"{100 * tracks[k][o].bp(x, y) / max(1, nonsat(o, x, y)):.1f}" if y > x else "NA"
edge_rows = []
with open(f"{a.out}.edge_list.tsv", "w") as out:
    out.write("chromosome\tblock_start\tblock_end\tblock_kb\tside\tflank_kb\t" + "\t".join(
        f"{k.split(' (')[0]}_%_0-{d}kb" for k in CLASSES[:2] for d in (10, 50, 200)) + "\tmain_short_motifs_0-50kb\tjoin_within_10kb\n")
    for o in chroms:
        for b in blocks[o]:
            for side in ("left", "right"):
                e = b[0] if side == "left" else b[1]; fl = (b[0] if side == "left" else olen[o] - b[1]) / 1e3
                j = any(abs(x - e) <= 10000 for x in joins[o])
                r = [pct(k, o, *flank(o, b, side, 0, d)) for k in CLASSES[:2] for d in (10, 50, 200)]
                edge_rows.append((o, b, side, fl, r, j))
                out.write(f"{o}\t{b[0] + 1}\t{b[1]}\t{(b[1] - b[0]) / 1e3:.0f}\t{side}\t{fl:.0f}\t" + "\t".join(r)
                          + f"\t{main_motifs(o, *flank(o, b, side, 0, 50)) if fl else '-'}\t{'yes' if j else 'no'}\n")

# 3. which short motifs sit next to the satellite
near = {o: merge([flank(o, b, s, 0, NEAR // 1000) for b in blocks[o] for s in ("left", "right")]) for o in chroms}
near = {o: subtract([list(x) for x in near[o] if x[1] > x[0]], satm[o]) for o in chroms}
near_t = {o: Track(near[o]) for o in chroms}
near_bp = sum(e - s for o in chroms for s, e in near[o]); far_bp = bg_bp - near_bp
rows = []
for m, by in motif_t.items():
    nb = tb = 0
    for o, t in by.items():
        if o in near_t: tb += t.cum[-1]; nb += sum(near_t[o].bp(s, e) for s, e in t.iv)
    if not tb: continue
    fb = tb - nb
    fold = (nb / near_bp) / (fb / far_bp) if fb else float("inf")
    rows.append((nb, m, tb, fold, sum(motif_at[m]) / len(motif_at[m])))
rows.sort(reverse=True)
with open(f"{a.out}.motifs.tsv", "w") as out:
    out.write(f"motif\tlength\tmean_AT_%\tbp_within_{NEAR // 1000}kb_of_a_block_edge\tbp_elsewhere\t%_of_near_bp\t%_of_far_bp\tfold\n")
    for nb, m, tb, fold, at in rows:
        if tb >= 1000: out.write(f"{m}\t{len(m)}\t{at:.0f}\t{nb}\t{tb - nb}\t{100 * nb / near_bp:.3f}\t{100 * (tb - nb) / far_bp:.3f}\t{fold:.2f}\n")

# satellite-flank motifs, chosen by rule: >= FLANK_BP within 100 kb of a block edge and >= FLANK_FOLD x enriched there
flank_motifs = [m for nb_, m, tb, fold, at in rows if nb_ >= FLANK_BP and fold >= FLANK_FOLD]
flank_t = {o: Track(merge([list(x) for m in flank_motifs if o in motif_t[m] for x in motif_t[m][o].iv])) for o in olen}

# 4. runs of short AT-rich repeat and of the satellite-flank motifs: where are they?
def find_runs(tr):
    runs = []
    for o in chroms:
        L, cur = olen[o], None
        for x in range(0, L, RUN_WIN):
            y = min(L, x + RUN_WIN); d = nonsat(o, x, y)
            hit = d > 0 and tr[o].bp(x, y) / d >= RUN_COVER
            if hit and cur and x - cur[1] <= RUN_WIN: cur[1] = y
            elif hit: cur = [x, y]; runs.append([o, cur])
    return [(o, s, e) for o, (s, e) in runs if e - s >= RUN_MIN]
runs = {"short AT-rich": find_runs(tracks[SAT_K]), "satellite-flank motifs": find_runs(flank_t)}
with open(f"{a.out}.runs.tsv", "w") as out:
    out.write("repeat\tchromosome\tstart\tend\tkb\tcovered_%\tmain_motifs\tposition_along_chromosome\t"
              "kb_to_nearest_satellite_block\tkb_to_chromosome_end\n")
    for name, tr in (("short AT-rich", tracks[SAT_K]), ("satellite-flank motifs", flank_t)):
        for o, s, e in runs[name]:
            ds = min((max(0, b[0] - e, s - b[1]) for b in blocks[o]), default=None)
            out.write(f"{name}\t{o}\t{s + 1}\t{e}\t{(e - s) / 1e3:.0f}\t{100 * tr[o].bp(s, e) / max(1, nonsat(o, s, e)):.0f}\t"
                      + main_motifs(o, s, e) + f"\t{(s + e) / 2 / olen[o]:.2f}\t"
                      + (f"{ds / 1e3:.0f}" if ds is not None else "no block") + f"\t{min(s, olen[o] - e) / 1e3:.0f}\n")

# 5. windows for plotting
win = {}
with open(f"{a.out}.windows.tsv", "w") as out:
    out.write("chromosome\tstart\tend\tsat296_%\t" + "\t".join(f"{k} %" for k in CLASSES) + "\tsatellite-flank motifs %\n")
    for o in chroms:
        win[o] = []
        for x in range(0, olen[o], WIN):
            y = min(olen[o], x + WIN); w = y - x
            v = [100 * sat_t[o].bp(x, y) / w] + [100 * tracks[k][o].bp(x, y) / w for k in CLASSES] + [100 * flank_t[o].bp(x, y) / w]
            win[o].append((x, y, v)); out.write(f"{o}\t{x}\t{y}\t" + "\t".join(f"{z:.1f}" for z in v) + "\n")

# summary
nb = sum(len(blocks[o]) for o in chroms)
print(f"chromosomes: {len(chroms)}, {sum(olen[o] for o in chroms) / 1e6:.1f} Mb; satellite blocks >= {MIN_SAT // 1000} kb: {nb} "
      f"({sum(b[1] - b[0] for o in chroms for b in blocks[o]) / 1e6:.1f} Mb), {2 * nb} edges, of which at a chromosome end: "
      f"{sum(1 for r in edge_rows if r[3] < 10)}, with a contig join within 10 kb: {sum(1 for r in edge_rows if r[5])}")
print("background on the chromosomes (% of non-satellite bp): " + ", ".join(f"{k} {bg[k]:.2f}" for k in CLASSES))
print(f"satellite-flank motifs (>= {FLANK_BP // 1000} kb within {NEAR // 1000} kb of a block edge, >= {FLANK_FOLD}x): {', '.join(flank_motifs)}; Mb in "
      + ", ".join(f"{n} {sum(flank_t[o].cum[-1] for o in objs) / 1e6:.2f}" for n, objs in
                  (("chromosomes", chroms), ("unlocalized", [o for o in others if "_unloc_" in o]), ("unplaced", [o for o in others if o.startswith("unplaced")]))))
for name, rr in runs.items():
    print(f"{name} runs (>= {RUN_MIN // 1000} kb at >= {RUN_COVER:.0%}): {len(rr)}, {sum(e - s for _, s, e in rr) / 1e3:.0f} kb, on "
          f"{len({o for o, _, _ in rr})} chromosomes, of which without a satellite block: {', '.join(sorted({o for o, _, _ in rr if not blocks[o]}, key=lambda o: int(o[3:]))) or 'none'}")

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, MUTED, BAR, SATC, ATC = "#2b2b2b", "#6b6b6b", "#e4e4e1", "#2a78d6", "#eb6834"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})

# chromosomes: bar = chromosome (blue = 296-bp satellite, black tick = contig join); above it short AT-rich repeat
# (orange), below it the satellite-flank motifs (green), each as % of every 50-kb window, full height = its 99th centile
# (higher values clipped)
pick = lambda i: max(5.0, sorted(v[i] for o in chroms for _, _, v in win[o])[int(0.99 * sum(len(win[o]) for o in chroms))])
CAP_AT, CAP_OT, OTC = pick(1), pick(5), "#1baf7a"
fig, ax = plt.subplots(figsize=(10, 0.36 * len(chroms) + 1.2))
for i, o in enumerate(chroms):
    yb = len(chroms) - 1 - i
    ax.add_patch(plt.Rectangle((0, yb - 0.09), olen[o] / 1e6, 0.18, color=BAR, lw=0))
    for s, e in satm[o]: ax.add_patch(plt.Rectangle((s / 1e6, yb - 0.09), (e - s) / 1e6, 0.18, color=SATC, lw=0))
    for x in joins[o]: ax.plot([x / 1e6] * 2, [yb - 0.09, yb + 0.09], color=INK, lw=0.6)
    xs = [((x + y) / 2) / 1e6 for x, y, _ in win[o]]
    ax.fill_between(xs, yb + 0.11, [yb + 0.11 + min(v[1], CAP_AT) / CAP_AT * 0.36 for _, _, v in win[o]], color=ATC, lw=0, step="mid")
    ax.fill_between(xs, yb - 0.11, [yb - 0.11 - min(v[5], CAP_OT) / CAP_OT * 0.36 for _, _, v in win[o]], color=OTC, lw=0, step="mid")
ax.set_yticks(range(len(chroms))); ax.set_yticklabels(chroms[::-1]); ax.set_ylim(-0.7, len(chroms) - 0.2)
ax.set_xlim(0, max(olen[o] for o in chroms) / 1e6 * 1.01); ax.set_xlabel("Mb")
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
ax.tick_params(axis="y", length=0)
h = [plt.Rectangle((0, 0), 1, 1, color=SATC), plt.Line2D([], [], color=INK, lw=0.8), plt.Rectangle((0, 0), 1, 1, color=ATC),
     plt.Rectangle((0, 0), 1, 1, color=OTC)]
ax.legend(h, ["296-bp satellite", "contig join", f"above: short AT-rich tandem repeat (3-12 bp, A+T >= {AT_MIN}%); full height = {CAP_AT:.0f}% of a 50-kb window or more",
              f"below: satellite-flank motifs ({', '.join(flank_motifs)}); full height = {CAP_OT:.0f}% or more"], loc="lower right", frameon=False, fontsize=7)
ax.set_title("B. juncea Bjuncea_v2: 296-bp satellite, short AT-rich tandem repeat and the satellite-flank motifs", loc="left", color=INK, fontsize=9)
fig.tight_layout(); fig.savefig(f"{a.out}.chromosomes.png", dpi=200); fig.savefig(f"{a.out}.chromosomes.pdf"); plt.close(fig)

# edge profile: fold over the chromosome-wide level, against distance from a satellite block edge
prof = [l.rstrip("\n").split("\t") for l in open(f"{a.out}.edges.tsv")][1:]
prof = [r for r in prof if r[0] == "chromosomes" and "-" in r[1] and r[1][0].isdigit()]
labels = [r[1] for r in prof]
fig, ax = plt.subplots(figsize=(6.5, 3.6))
for i, (k, col, mk) in enumerate(zip(CLASSES, (ATC, "#1baf7a", SATC, "#e87ba4"), ("o", "s", "^", "D"))):
    ys = [float(r[5 + 2 * i]) for r in prof]
    ax.plot(range(len(ys)), [max(y, 0.01) for y in ys], color=col, lw=2 if i == 0 else 1.5, marker=mk, ms=4 if i else 5, label=k)
ax.axhline(1, color=MUTED, lw=0.8, ls="--"); ax.text(len(labels) - 0.7, 1, "chromosome-wide\nlevel", va="center", fontsize=7, color=MUTED)
ax.set_yscale("log"); ax.set_ylim(0.008, 30); ax.set_yticks([0.01, 0.1, 1, 10]); ax.set_yticklabels(["0.01 or less", "0.1", "1", "10"])
ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels); ax.set_xlabel("distance from the edge of a satellite block (kb)")
ax.set_ylabel("fold over the chromosome-wide level"); ax.set_xlim(-0.3, len(labels) + 0.6)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.legend(frameon=False, fontsize=7, loc="upper right", ncol=2)
ax.set_title(f"Tandem repeat next to the {nb} satellite blocks >= {MIN_SAT // 1000} kb in the chromosomes", loc="left", color=INK, fontsize=9)
fig.tight_layout(); fig.savefig(f"{a.out}.edges.png", dpi=200); fig.savefig(f"{a.out}.edges.pdf"); plt.close(fig)
