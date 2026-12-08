#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""One bar per chromosome (or scaffold) showing where the telomere arrays and the 296-bp satellite sit, with the
assembly gaps or contig joins. Works on the old assembly, on YaHS scaffolds before curation and on the final chromosomes,
so the three can be compared at the same scale.
  red block at a bar end      telomere cap (array within 10 kb of the end, pointing outwards)
  purple block at a bar end   array at the end but pointing inwards
  orange block on the bar     internal telomere array (>= --min-internal bp); the triangle above points the way the
                              G-rich strand runs, black outline = at an assembly gap or contig join
  blue                        296-bp satellite arrays
  black tick                  assembly gap (N run) or contig join
  green                       components whose name starts with --mark (e.g. h2tg: sequence taken from hap2 in step 7;
                              the tracks cover the hap1 contigs only, so nothing is drawn on it)
The summary also counts sequences with a telomere cap at one end and >= 50 kb of satellite in the last 200 kb at the
other: the telomere ... arm ... satellite pattern expected if the satellite is centromeric.
Inputs: a layout, either an AGP (tracks given in contig coordinates are lifted onto the scaffolds, and contig joins are
drawn) or a lengths file (.fai, .genome, chrom.sizes; tracks already in these coordinates); BEDs from contig_telomeres.py
and trf_satellite_bed.py; optionally an N-run BED and the step 6b groups BED (adds the group to each label), or a
table whose first two columns are sequence and label (e.g. 07_final/chr_to_group.tsv, the 6b group of each chromosome).
Usage: python3 telomere_ideogram.py layout.agp|lengths --telomeres tel.bed --satellite sat.bed [--gaps gaps.bed]
       [--groups grouping.groups.bed | --labels chr_to_group.tsv] [--only REGEX] [--mark h2tg] [--min-len 1000000]
       [--order natural|length] [--xmax Mb] [--title T] [--out prefix]
Output: <prefix>.png, <prefix>.pdf, summary on stdout
"""
import argparse, collections, re
ap = argparse.ArgumentParser(); ap.add_argument("layout")
ap.add_argument("--telomeres", required=True); ap.add_argument("--satellite"); ap.add_argument("--gaps"); ap.add_argument("--groups")
ap.add_argument("--labels"); ap.add_argument("--only", help="draw only sequences whose whole name matches this regex")
ap.add_argument("--mark", help="shade AGP components whose name starts with this prefix")
ap.add_argument("--min-len", type=int, default=1000000); ap.add_argument("--min-internal", type=int, default=2000)
ap.add_argument("--order", choices=("natural", "length"), default="natural"); ap.add_argument("--xmax", type=float)
ap.add_argument("--title", default=""); ap.add_argument("--out", default="telomere_ideogram")
ap.add_argument("--sat-label", default="296-bp satellite", help="legend name of the satellite (P. dominula: 169-bp satellite)")
a = ap.parse_args()

length, parts, joins = {}, collections.defaultdict(list), collections.defaultdict(list)
marked = collections.defaultdict(list)               # object -> (start, end) of --mark components
if a.layout.endswith(".agp"):
    prev = None
    for l in open(a.layout):
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t")
        o, ob, oe = f[0], int(f[1]), int(f[2]); length[o] = max(length.get(o, 0), oe)
        if f[4] in ("N", "U"): joins[o].append(ob - 1)
        else:
            parts[f[5]].append((o, ob - 1, oe, int(f[6]) - 1, int(f[7]), f[8]))
            if prev and prev[0] == o and prev[4] not in ("N", "U"): joins[o].append(ob - 1)   # two contigs with no gap
            if a.mark and f[5].startswith(a.mark): marked[o].append((ob - 1, oe))
        prev = f
else:
    for l in open(a.layout):
        f = l.split()
        if len(f) >= 2: length[f[0]] = int(f[1])
def lift(c, s, e, st):
    """contig interval -> [(object, start, end, strand)]; identity without an AGP"""
    if not parts: return [(c, s, e, st)]
    out = []
    for o, ob, oe, cb, ce, ori in parts.get(c, ()):
        x0, x1 = max(s, cb), min(e, ce)
        if x0 >= x1: continue
        if ori == "-": out.append((o, ob + (ce - x1), ob + (ce - x0), {"+": "-", "-": "+"}.get(st, st)))
        else: out.append((o, ob + (x0 - cb), ob + (x1 - cb), st))
    return out
def bed(fn):
    for l in open(fn):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 3 and not l.startswith(("#", "track")): yield f
tel = collections.defaultdict(list)                 # object -> (start, end, G|C)
for f in bed(a.telomeres):
    for o, s, e, st in lift(f[0], int(f[1]), int(f[2]), f[5] if len(f) > 5 else "."): tel[o].append((s, e, st))
sat = collections.defaultdict(list)
if a.satellite:
    for f in bed(a.satellite):
        for o, s, e, _ in lift(f[0], int(f[1]), int(f[2]), "."): sat[o].append((s, e))
if a.gaps:
    for f in bed(a.gaps):
        for o, s, e, _ in lift(f[0], int(f[1]), int(f[2]), "."): joins[o].append((s + e) // 2)
grp = collections.defaultdict(collections.Counter)
if a.groups:
    for f in bed(a.groups):
        for o, s, e, _ in lift(f[0], int(f[1]), int(f[2]), "."): grp[o][f[3].rstrip("*")] += e - s

def num(n):
    m = re.findall(r"\d+", n); return (int(m[-1]) if m else 1 << 30, n)
label = {}
if a.labels:
    for l in open(a.labels):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 2: label[f[0]] = f[1]
seqs = [o for o in length if length[o] >= a.min_len and (not a.only or re.fullmatch(a.only, o))]
seqs.sort(key=num if a.order == "natural" else (lambda o: -length[o]))

def classify(o):
    """caps and inward arrays at each end, internal arrays (start, end, strand, at_join)"""
    L, end = length[o], 10000
    capL = capR = inL = inR = False; internal = []
    js = joins.get(o, [])
    for s, e, st in tel[o]:
        if s < end: capL |= st == "-"; inL |= st == "+"
        elif e > L - end: capR |= st == "+"; inR |= st == "-"
        elif e - s >= a.min_internal: internal.append((s, e, st, any(abs(j - s) < 5000 or abs(j - e) < 5000 for j in js)))
    return capL, capR, inL and not capL, inR and not capR, internal

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
xmax = a.xmax or max(length[o] for o in seqs) / 1e6
fig, ax = plt.subplots(figsize=(8.5, 0.24 * len(seqs) + 1.4))
RED, PURPLE, ORANGE, BLUE, GREY, GREEN = "#c0392b", "#7d3c98", "#e67e22", "#2e4a7d", "#d5d8dc", "#27ae60"
capw = xmax * 0.006
tot = collections.Counter()
for i, o in enumerate(seqs):
    y = len(seqs) - 1 - i; L = length[o] / 1e6
    ax.add_patch(Rectangle((0, y - 0.22), L, 0.44, color=GREY, lw=0))
    for s, e in marked[o]:
        ax.add_patch(Rectangle((s / 1e6, y - 0.22), max((e - s) / 1e6, xmax * 0.0015), 0.44, color=GREEN, lw=0))
    for s, e in sat[o]:
        ax.add_patch(Rectangle((s / 1e6, y - 0.22), max((e - s) / 1e6, xmax * 0.0015), 0.44, color=BLUE, lw=0))
    for j in joins.get(o, []):
        ax.plot([j / 1e6] * 2, [y - 0.3, y + 0.3], color="k", lw=0.5)
    capL, capR, inL, inR, internal = classify(o)
    for flag, x, col in ((capL, 0, RED), (capR, L - capw, RED), (inL, 0, PURPLE), (inR, L - capw, PURPLE)):
        if flag: ax.add_patch(Rectangle((x, y - 0.32), capw, 0.64, color=col, lw=0))
    for s, e, st, atj in internal:
        ax.add_patch(Rectangle(((s + e) / 2e6 - capw / 2, y - 0.32), capw, 0.64, color=ORANGE, lw=0))
        ax.plot((s + e) / 2e6, y + 0.48, marker=">" if st == "+" else "<", ms=4.5, color=ORANGE,
                mec="k" if atj else ORANGE, mew=0.6, ls="none")
    lab = re.sub(r"^HiC_scaffold_", "chr", o); lab = re.sub(r"^scaffold_", "scf", lab)
    if grp[o]:
        g = [k for k, v in grp[o].most_common() if v >= 0.1 * length[o]]
        lab += " " + "+".join(g[:3])
    if o in label: lab += " · " + label[o]
    ax.text(-xmax * 0.01, y, lab, ha="right", va="center", fontsize=6.5)
    note = "T2T" if capL and capR else ""
    if internal: note += (" " if note else "") + f"{len(internal)} internal"
    ax.text(L + xmax * 0.01, y, note, ha="left", va="center", fontsize=6, fontweight="bold" if capL and capR else "normal")
    tot["seq"] += 1; tot["bp"] += length[o]; tot["capped"] += capL + capR; tot["t2t"] += capL and capR
    tot["inward"] += inL + inR; tot["internal"] += len(internal); tot["internal_at_join"] += sum(x[3] for x in internal)
    tot["sat"] += sum(e - s for s, e in sat[o])
    endsat = lambda lo, hi: sum(max(0, min(e, hi) - max(s, lo)) for s, e in sat[o]) >= 50000   # >= 50 kb in 200 kb
    satL, satR = endsat(0, 200000), endsat(length[o] - 200000, length[o])
    tot["tel_sat"] += (capL and satR and not capR) or (capR and satL and not capL)
ax.set_xlim(-xmax * 0.13, xmax * 1.08); ax.set_ylim(-0.8, len(seqs) - 0.2)
ax.set_yticks([]); ax.set_xlabel("Mb"); ax.spines[["left", "right", "top"]].set_visible(False)
ax.set_xticks([x for x in range(0, int(xmax) + 1, 2 if xmax > 12 else 1)])
handles = [Rectangle((0, 0), 1, 1, color=RED), Rectangle((0, 0), 1, 1, color=PURPLE), Rectangle((0, 0), 1, 1, color=ORANGE),
           Line2D([], [], marker=">", color=ORANGE, mec="k", ls="none"),
           Rectangle((0, 0), 1, 1, color=BLUE), Line2D([], [], color="k", lw=0.8)]
names = ["telomere at a chromosome end", "telomere at an end, facing inwards",
         "internal telomere array (arrow above: direction)", "arrow outlined: the array sits at a gap/join",
         a.sat_label, "gap / contig join"]
if not any(sat[o] for o in seqs):
    k = names.index(a.sat_label); del handles[k], names[k]
if any(marked[o] for o in seqs):
    handles.append(Rectangle((0, 0), 1, 1, color=GREEN)); names.append(f"sequence from {a.mark}… components (hap2)")
ax.legend(handles, names, fontsize=6.5, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False)
summary = (f"{tot['seq']} sequences >= {a.min_len/1e6:g} Mb ({tot['bp']/1e6:.1f} Mb); capped ends {tot['capped']}/"
           f"{2 * tot['seq']}; T2T {tot['t2t']}; inward end arrays {tot['inward']}; internal arrays {tot['internal']} "
           f"({tot['internal_at_join']} at a gap/join); satellite {tot['sat']/1e6:.1f} Mb; telomere at one end and satellite "
           f"block at the other {tot['tel_sat']}")
ax.set_title((a.title + "\n" if a.title else "") + summary.replace("; satellite", ";\nsatellite"), fontsize=8,
             pad=8 + 10 * -(-len(names) // 3))   # clear of the legend rows
fig.tight_layout(); fig.savefig(a.out + ".png", dpi=200); fig.savefig(a.out + ".pdf")
print(summary); print(f"wrote {a.out}.png and {a.out}.pdf")
