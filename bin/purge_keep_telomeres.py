#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Overrule purge_dups where it would remove a chromosome end (step 2b of the P. dominula and L. flavolineata kits).

Rule: purging may not remove a telomere-capped end of a contig of >= 100 kb (the size step 3 counts), unless the whole
contig goes and the contig it duplicates (purge_dups' partner, column 5 of dups.bed) has a capped end of its own.
Capped end, as in step 3 (contig_telomeres.py): a telomere array within 10 kb of the end, C-rich strand at the left end,
G-rich at the right end.
Why: on P. dominula (9 Nov 2026) purge_dups trimmed 34.6 kb, including the telomere, off the left end of a 5.56 Mb Flye
contig because that stretch matched part of another contig.

Usage: purge_keep_telomeres.py dups.bed contigs.telomeres.bed contigs.fa.fai > dups.kept.bed 2> dups.overruled.txt
"""
import sys

if len(sys.argv) != 4:
    sys.exit(__doc__)
dups, tel, fai = sys.argv[1:4]
MIN = 100000
length = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai) if l.strip()}
caps = {}   # contig -> [(start, end)] of arrays that cap an end
for l in open(tel):
    f = l.rstrip("\n").split("\t")
    if len(f) >= 6 and ((f[3] == "left_end" and f[5] == "-") or (f[3] == "right_end" and f[5] == "+")):
        caps.setdefault(f[0], []).append((int(f[1]), int(f[2])))

applied = overruled = 0
print("contig\tlength\tstart\tend\ttype\tpartner\tkept_because", file=sys.stderr)
for l in open(dups):
    f = l.rstrip("\n").split("\t")
    if len(f) < 4:
        continue
    c, s, e, kind = f[0], int(f[1]), int(f[2]), f[3]
    partner = f[4] if len(f) > 4 else ""
    n = length.get(c, 0)
    if n >= MIN and any(b < e and s < end for b, end in caps.get(c, [])):
        whole = s == 0 and e >= n
        if not (whole and partner in caps):
            why = "would trim a capped end" if not whole else f"duplicate of {partner or 'no named contig'}, which has no capped end"
            print(f"{c}\t{n}\t{s}\t{e}\t{kind}\t{partner}\t{why}", file=sys.stderr)
            overruled += 1
            continue
    sys.stdout.write(l if l.endswith("\n") else l + "\n")
    applied += 1
print(f"# purge_dups entries applied: {applied}; overruled to keep a chromosome end: {overruled}", file=sys.stderr)
