#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Final assembly: drop excluded sequences (e.g. mitochondrial), sort by length, name chromosomes chr01.. (>= --min-chrom)
and the rest unplaced_001.., and rename the AGP to match. Writes <out>.fa, <out>.agp and <out>.names.tsv (old -> new).
With --layout (curated.layout.tsv from auto_curate.py) the roles come from the layout instead of the size cut-off:
chromosomes chr01.. by size, their unlocalized pieces chr05_unloc_1.. (by size), the rest unplaced. Scaffolds are matched to
layout rows by their first component, so a layout edited in Juicebox still matches except where a scaffold now starts
with a different piece; those become unplaced, with a warning.
Usage: python3 rename_by_size.py curated.FINAL.fa curated.FINAL.agp --exclude mito.txt --min-chrom 1000000
       [--layout curated.layout.tsv] --out Bjuncea_v2
"""
import argparse, collections, sys
ap = argparse.ArgumentParser(); ap.add_argument("fasta"); ap.add_argument("agp")
ap.add_argument("--exclude"); ap.add_argument("--min-chrom", type=int, default=1000000); ap.add_argument("--out", required=True)
ap.add_argument("--layout")
a = ap.parse_args()
excl = {l.split()[0] for l in open(a.exclude) if l.strip()} if a.exclude else set()
seqs, name, buf = {}, None, []
for line in open(a.fasta):
    if line.startswith(">"):
        if name: seqs[name] = "".join(buf)
        name, buf = line[1:].split()[0], []
    else: buf.append(line.strip())
if name: seqs[name] = "".join(buf)
keep = sorted((n for n in seqs if n not in excl), key=lambda n: -len(seqs[n]))
unloc = []
if a.layout:
    role = {}
    for line in open(a.layout):
        f = line.rstrip("\n").split("\t")
        if f[0] != "line": role[f[7]] = (f[2], f[1])          # first component -> (role, layout name)
    first = {}
    for line in open(a.agp):
        f = line.rstrip("\n").split("\t")
        if not line.startswith("#") and len(f) > 8 and f[4] == "W": first.setdefault(f[0], f"{f[5]}:{f[6]}-{f[7]}")
    lay = {n: role.get(first.get(n), ("unmatched", "")) for n in keep}
    chroms = [n for n in keep if lay[n][0] == "chrom"]
    unloc = [n for n in keep if lay[n][0] == "unloc"]
    for n in keep:
        if lay[n][0] == "unmatched": print(f"WARNING: {n} ({len(seqs[n])} bp) starts with a piece not in the layout: unplaced", file=sys.stderr)
else:
    chroms = [n for n in keep if len(seqs[n]) >= a.min_chrom]
width = max(2, len(str(len(chroms))))
new = {n: f"chr{i+1:0{width}d}" for i, n in enumerate(chroms)}
if unloc:
    parent = {lay[n][1]: new[n] for n in chroms}
    k = collections.Counter()
    for n in unloc:                                        # keep is sorted by length, so _unloc_1 is the longest
        p = parent.get(lay[n][1].rsplit("_unloc", 1)[0])
        if p: k[p] += 1; new[n] = f"{p}_unloc_{k[p]}"
rest = [n for n in keep if n not in new]
new.update({n: f"unplaced_{i+1:03d}" for i, n in enumerate(rest)})
with open(f"{a.out}.fa", "w") as fh:
    for n in keep:
        s = seqs[n]; fh.write(f">{new[n]}\n" + "\n".join(s[i:i+80] for i in range(0, len(s), 80)) + "\n")
with open(f"{a.out}.names.tsv", "w") as fh:
    fh.write("new\told\tlength\n")
    for n in keep: fh.write(f"{new[n]}\t{n}\t{len(seqs[n])}\n")
with open(f"{a.out}.agp", "w") as fh:
    for line in open(a.agp):
        if line.startswith("#"): fh.write(line); continue
        f = line.rstrip("\n").split("\t")
        if f[0] in new: f[0] = new[f[0]]; fh.write("\t".join(f) + "\n")
nunloc = sum("_unloc_" in v for v in new.values())
print(f"{len(chroms)} chromosomes ({'from the layout' if a.layout else f'>= {a.min_chrom/1e6:.1f} Mb'}), {nunloc} unlocalized, "
      f"{len(rest)} unplaced, {len(excl & set(seqs))} excluded")
