"""Contact map of a JBAT layout from a juicer_tools dump (one sequence 'assembly'), with the layout's lines marked.
Usage: plot_jbat_map.py dump.txt.gz curated_JBAT.assembly curated.layout.tsv out.png [--bin 250000]"""
import sys, gzip, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, LinearSegmentedColormap
ap = argparse.ArgumentParser(); ap.add_argument("dump"); ap.add_argument("assembly"); ap.add_argument("layout"); ap.add_argument("out")
ap.add_argument("--bin", type=int, default=250000); ap.add_argument("--title", default="")
a = ap.parse_args()
size, lines = {}, []
for l in open(a.assembly):
    if l.startswith(">"): f = l[1:].split(); size[int(f[1])] = int(f[2])
    elif l.strip(): lines.append([abs(int(x)) for x in l.split()])
spans, x = [], 0
for ln in lines:
    n = sum(size[i] for i in ln); spans.append((x, x + n)); x += n
total = x
rows = [l.rstrip("\n").split("\t") for l in open(a.layout)][1:]
names = [r[1] for r in rows]; roles = [r[2] for r in rows]
assert len(names) == len(spans), (len(names), len(spans))
nb = total // a.bin + 1
M = np.zeros((nb, nb))
for l in gzip.open(a.dump, "rt"):
    i, j, v = l.split(); i, j = int(i) // a.bin, int(j) // a.bin; v = float(v)
    M[i, j] += v
    if i != j: M[j, i] += v
M[M == 0] = np.nan
cmap = LinearSegmentedColormap.from_list("w2r", ["#ffffff", "#f4c7c3", "#d9534f", "#8b1a12"]); cmap.set_bad("#ffffff")
vals = M[~np.isnan(M)]
fig, ax = plt.subplots(figsize=(9.5, 9.5))
ax.imshow(M, cmap=cmap, norm=LogNorm(vmin=max(1, np.percentile(vals, 60)), vmax=np.percentile(vals, 99.8)), alpha=1,
          interpolation="nearest", extent=(0, total / 1e6, total / 1e6, 0))
chrom_end = max(e for (s, e), r in zip(spans, roles) if r in ("chrom", "unloc"))
for (s, e), nm, r in zip(spans, names, roles):
    if r == "chrom":
        # chromosome plus its unlocalized pieces: one box
        e2 = e
        k = names.index(nm)
        while k + 1 < len(names) and roles[k + 1] == "unloc" and names[k + 1].startswith(nm + "_unloc"): k += 1; e2 = spans[k][1]
        ax.add_patch(plt.Rectangle((s / 1e6, s / 1e6), (e2 - s) / 1e6, (e2 - s) / 1e6, fill=False, lw=0.6, ec="#2b4b7e"))
        if e - s > 2.5e6: ax.text((s + e) / 2e6, -1.0, nm, ha="center", va="bottom", fontsize=6, rotation=90)
ax.axvline(chrom_end / 1e6, color="#59636f", lw=0.6, ls="--"); ax.axhline(chrom_end / 1e6, color="#59636f", lw=0.6, ls="--")
ax.set_xlim(0, total / 1e6); ax.set_ylim(total / 1e6, 0)
ax.set_xlabel("Mb (chromosomes largest first, each followed by its unlocalized pieces; unplaced after the dashed line)", fontsize=8)
ax.tick_params(labelsize=7)
if a.title: ax.set_title(a.title, fontsize=9, pad=28)
fig.tight_layout(); fig.savefig(a.out, dpi=170)
print("bins", nb, "total Mb", round(total / 1e6, 1), "chromosome+unloc Mb", round(chrom_end / 1e6, 1))
