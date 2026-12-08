#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Satellite arrays from Tandem Repeats Finder output (-ngs format), as BED (merged within 1 kb, >= 2 kb).
Default: the B. juncea 296-bp satellite, periods 285-305 bp or two or three times that, as in the paper's Methods.
Another satellite: --ranges with its period ranges and --name (P. dominula, 10 Nov 2026: the top period in
06_tracks/contigs.trf_periods.tsv, 169 bp, and two to four times it, each +-3%: 164-174,328-348,492-522,656-696).
Usage: python3 trf_satellite_bed.py trf.txt [--ranges 285-305,580-600,870-900] [--name sat296] > satellite.bed
"""
import collections, argparse
ap = argparse.ArgumentParser(); ap.add_argument("trf")
ap.add_argument("--ranges", default="285-305,580-600,870-900", help="period ranges in bp, comma-separated")
ap.add_argument("--name", default="sat296", help="name in column 4")
a = ap.parse_args()
ranges = [tuple(int(x) for x in r.split("-")) for r in a.ranges.split(",") if r]
iv = collections.defaultdict(list); scaf = None
for line in open(a.trf):
    if line.startswith("@"): scaf = line[1:].strip(); continue
    f = line.split()
    if len(f) > 3 and f[2].isdigit():
        p = int(f[2])
        if any(lo <= p <= hi for lo, hi in ranges): iv[scaf].append((int(f[0]) - 1, int(f[1])))
for c in iv:
    out = []
    for s, e in sorted(iv[c]):
        if out and s <= out[-1][1] + 1000: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    for s, e in out:
        if e - s >= 2000: print(f"{c}\t{s}\t{e}\t{a.name}\t{e-s}\t.")
