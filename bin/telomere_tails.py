#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Telomere arrays a little way in from a contig end (step 6b of the P. dominula and L. flavolineata kits).

Rule (10 Nov 2026): a telomere array of >= 2 kb that faces a contig end (C-rich strand toward the left end, G-rich toward
the right end, as step 3 counts caps) and lies within 100 kb of that end marks the chromosome end. The contig is cut at
the array's outer edge, so the array caps the piece holding the rest of the contig; the sequence beyond it, which cannot
continue the same chromosome, becomes a piece of its own. Left alone: ends already capped within 10 kb (including an
array that a verified cut leaves within 10 kb of a piece end). Arrays further in are not cut here: those are for the
Hi-C cut test and the fusion check (6c).
Why: four ends of the P. dominula Flye contigs carry an array 30-68 kb in from the end (contig_305 R, contig_330 R,
contig_233 R, contig_571 L). contig_305 R and contig_330 R are where both public P. dominula assemblies have telomeres
at the old HiC_scaffold_10 and _11 breakpoints (Reassembly_2026-10/other_species_telomeres).
Ends made by a verified cut (12 Nov 2026): the same rule applies to the ends of the pieces a verified YaHS break leaves,
as the layout already counts caps at them. L. flavolineata ptg000061l_1 is cut at 718,000 and carries a 33.4-kb array
facing that cut 16.6 kb in from it; the piece went in at the right end of G06 with the array 16.6 kb from the
chromosome end, too far in to count as a cap. Only arrays inside the piece count. P. dominula and B. juncea have no such
end (their arrays near cut ends are within 10 kb, so those ends are capped already).

Usage: python3 telomere_tails.py contigs.telomeres.bed contigs.genome [--cuts junctions_yahs.cuts.tsv]
       [--max-tail 100000] [--min-array 2000] > telomere_tails.cuts.tsv
Output: contig, cut position, "telomere_tail" (the format of junctions_yahs.cuts.tsv); one line per end on stderr.
"""
import sys, argparse, collections

ap = argparse.ArgumentParser()
ap.add_argument("telomeres"); ap.add_argument("lengths"); ap.add_argument("--cuts")
ap.add_argument("--max-tail", type=int, default=100000); ap.add_argument("--min-array", type=int, default=2000)
a = ap.parse_args()
W = 10000   # cap window, as in contig_telomeres.py
length = {l.split()[0]: int(l.split()[1]) for l in open(a.lengths) if l.strip()}
arr = collections.defaultdict(list)
for l in open(a.telomeres):
    f = l.rstrip("\n").split("\t")
    if len(f) >= 6: arr[f[0]].append((int(f[1]), int(f[2]), f[5]))
cuts = collections.defaultdict(list)
if a.cuts:
    for l in open(a.cuts):
        f = l.split()
        if len(f) > 1 and f[1].isdigit(): cuts[f[0]].append(int(f[1]))

n = 0
for c, L in length.items():
    ts = arr.get(c, [])
    bounds = [0] + sorted(x for x in set(cuts[c]) if 0 < x < L) + [L]
    for s, t in zip(bounds, bounds[1:]):   # each piece the verified cuts leave (the whole contig if none)
        inside = [(b, e, st) for b, e, st in ts if b >= s and e <= t]
        # left end of the piece: C-rich arrays ("-"); cut at the outermost qualifying array's start
        where = "L" if s == 0 else f"L of piece {s + 1}-{t}"
        if not any(st == "-" and b < s + W for b, e, st in inside):
            q = [(b, e) for b, e, st in inside if st == "-" and e - b >= a.min_array and b <= s + a.max_tail]
            if q:
                b, e = min(q)
                print(f"{c}\t{b}\ttelomere_tail"); n += 1
                print(f"{c}\t{where}\tarray {b}-{e} ({e - b} bp): tail of {b - s} bp cut off", file=sys.stderr)
        # right end of the piece: G-rich arrays ("+"); cut at the outermost qualifying array's end
        where = "R" if t == L else f"R of piece {s + 1}-{t}"
        if not any(st == "+" and e > t - W for b, e, st in inside):
            q = [(b, e) for b, e, st in inside if st == "+" and e - b >= a.min_array and e >= t - a.max_tail]
            if q:
                b, e = max(q, key=lambda x: x[1])
                print(f"{c}\t{e}\ttelomere_tail"); n += 1
                print(f"{c}\t{where}\tarray {b}-{e} ({e - b} bp): tail of {t - e} bp cut off", file=sys.stderr)
print(f"# telomere tails cut: {n}", file=sys.stderr)
