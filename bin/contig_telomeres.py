#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Telomere arrays in an assembly (contigs or scaffolds).

Arrays are >= 3 tandem copies of the motif (G-rich strand given) or its reverse complement, merged within 1 kb.
An end is "capped" if an array lies within 10 kb of it in telomere orientation: C-rich (reverse complement) at the
left end, G-rich at the right end. T2T = a sequence capped at both ends. Internal arrays (>= 2 kb, > 10 kb from an end)
are reported with whether they touch an assembly gap (N run), the sign of telomere-capped contig ends joined during
scaffolding.

Prints one summary line (tab-separated key/value pairs); --bed writes every array:
name, start, end, kind (left_end, right_end, internal, internal_at_gap), length, strand (+ G-rich, - C-rich).

Usage: contig_telomeres.py assembly.fa[.gz] TTAGG [--bed arrays.bed] [--min-seq 100000]
"""

import argparse
import gzip
import re


def sequences(path):
    opener = gzip.open if path.endswith(".gz") else open
    name, buf = None, []
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf).upper()


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("fasta")
    parser.add_argument("motif", help="telomere repeat unit, G-rich strand (e.g. TTAGG)")
    parser.add_argument("--bed", help="write every array to this BED file")
    parser.add_argument("--min-seq", type=int, default=100000, help="count ends of sequences at least this long")
    args = parser.parse_args()

    motif = args.motif.upper()
    revcomp = motif.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    g_rich = re.compile("(?:" + motif + ")" + "{3,}")
    c_rich = re.compile("(?:" + revcomp + ")" + "{3,}")
    gap = re.compile(r"N{10,}")

    n = ends = capped = wrong = t2t = internal = internal_gap = 0
    bed = open(args.bed, "w") if args.bed else None
    for name, seq in sequences(args.fasta):
        length = len(seq)
        hits = sorted(
            [(x.start(), x.end(), "G") for x in g_rich.finditer(seq)]
            + [(x.start(), x.end(), "C") for x in c_rich.finditer(seq)]
        )
        arrays = []
        for start, end, strand in hits:
            if arrays and start <= arrays[-1][1] + 1000:
                arrays[-1][1] = max(arrays[-1][1], end)
                arrays[-1][2][strand] += end - start
            else:
                arrays.append([start, end, {"G": (end - start) * (strand == "G"), "C": (end - start) * (strand == "C")}])
        gaps = [(x.start(), x.end()) for x in gap.finditer(seq)]
        left = right = False
        for start, end, bases in arrays:
            strand = "G" if bases["G"] >= bases["C"] else "C"
            kind = "internal"
            if start < 10000:
                kind = "left_end"
                left = left or strand == "C"
                wrong += strand != "C"
            elif end > length - 10000:
                kind = "right_end"
                right = right or strand == "G"
                wrong += strand != "G"
            elif end - start >= 2000:
                internal += 1 if length >= args.min_seq else 0
                if any(g0 - 1500 <= end and start <= g1 + 1500 for g0, g1 in gaps):
                    internal_gap += 1 if length >= args.min_seq else 0
                    kind = "internal_at_gap"
            if bed:
                bed.write(f"{name}\t{start}\t{end}\t{kind}\t{end - start}\t{'+' if strand == 'G' else '-'}\n")
        if length >= args.min_seq:
            n += 1
            ends += 2
            capped += left + right
            t2t += left and right
    if bed:
        bed.close()
    print(
        f"{args.fasta}\tsequences>={args.min_seq // 1000}kb\t{n}\tends\t{ends}\tends_capped\t{capped}\tT2T\t{t2t}"
        f"\twrong_orientation_end_arrays\t{wrong}\tinternal_arrays>=2kb\t{internal}\tinternal_at_gap\t{internal_gap}"
    )


if __name__ == "__main__":
    main()
