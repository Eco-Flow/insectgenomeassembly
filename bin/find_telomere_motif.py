#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Find the telomere repeat of a genome from its long reads (PacBio HiFi), before any assembly.

A read from a chromosome end stops where the DNA molecule stops, so its telomere array runs to one end of the read.
Each end of each read is searched for a tandem run of a unit of --min-unit to --max-unit bp that begins within --slack
bp of the end. Copies in an array differ a little (variant copies, read errors), so the run is the stretch where most
bases (more than --min-same) equal the base one unit further on. A run of at least --min-run bp counts; its unit is the
commonest word of that length in the run, and units that are themselves a shorter repeat (e.g. ATATAT) are left out.

Read from the end inwards, a telomere array is always on the same strand: the C-rich one (CCTAA), because the G-rich
strand (TTAGG) runs 5' to 3' towards the chromosome end. A satellite array that a read happens to end in is seen on
either strand about equally, and a read that lies inside an array has it at both ends (such reads are left out). Each
repeat is scored as its read ends on its commoner strand minus those on the other one; the repeat with the highest
score is reported as the G-rich strand, turned to end at its longest run of G (TTAGG, TTGCGTCTGGG), if at least
--min-ends read ends support it and at least --min-strand of them are on the same strand.

Usage: find_telomere_motif.py reads.fa[.gz]|reads.fq[.gz] [--max-reads 200000] [--out-prefix telomere_motif]
Output: <prefix>.txt (the repeat; empty if none was found) and <prefix>.candidates.tsv (every repeat found at read
ends, best first)
"""

import argparse
import collections
import gzip
import itertools
import operator
import statistics

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


def records(path):
    """Sequences of a FASTA or FASTQ file, gzipped or not"""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        first = handle.readline()
        if first.startswith("@"):
            line = first
            while line:
                seq = handle.readline().strip()
                handle.readline()
                handle.readline()
                yield seq.upper()
                line = handle.readline()
        elif first.startswith(">"):
            buf = []
            for line in handle:
                if line.startswith(">"):
                    yield "".join(buf).upper()
                    buf = []
                else:
                    buf.append(line.strip())
            yield "".join(buf).upper()


def primitive(unit):
    """True if the unit is not itself a repeat of a shorter unit"""
    n = len(unit)
    return all(unit != unit[q:] + unit[:q] for q in range(1, n) if n % q == 0)


def canonical(unit):
    """One name for a repeat, whatever its rotation"""
    return min(unit[i:] + unit[:i] for i in range(len(unit)))


def g_rich_rotation(unit):
    """The rotation that ends at the end of the longest run of G (TTAGG, TTGCGTCTGGG)"""
    doubled = unit + unit
    best_end, best_len = len(unit) - 1, -1
    for i in range(len(unit)):
        j = i
        while j < i + len(unit) and doubled[j] == "G":
            j += 1
        if j - i > best_len:
            best_len, best_end = j - i, j
    end = best_end % len(unit)
    return unit[end:] + unit[:end]


def end_run(s, args):
    """The tandem run that begins within --slack bp of the start of s: (length, unit) or None"""
    head = s[: args.slack + args.scan]
    probe = head[args.slack : args.slack + 200]
    best = None
    for p in range(args.min_unit, args.max_unit + 1):
        # quick test: most bases just past the slack equal the base one unit further on
        if len(probe) <= p or sum(map(operator.eq, probe, probe[p:])) < args.min_same * (len(probe) - p):
            continue
        same = list(map(operator.eq, head, head[p:]))  # same[k]: head[k] == head[k + p]
        cum = list(itertools.accumulate(same, initial=0))
        # the run begins at the first place within the slack from where most of the next 20 bases repeat
        start = next(
            (k for k in range(min(args.slack, len(same) - 20) + 1) if same[k] and cum[k + 20] - cum[k] >= 14), None
        )
        if start is None:
            continue
        # and ends where (bases that repeat) - min_same * (bases searched) is highest
        end = max(range(start + 1, len(same) + 1), key=lambda t: cum[t] - args.min_same * t)
        length = end - start + p
        score = cum[end] - cum[start]
        if length < args.min_run or (best is not None and score <= best[0]):
            continue
        run = head[start : start + length]
        unit = collections.Counter(run[i : i + p] for i in range(len(run) - p + 1)).most_common(1)[0][0]
        if "N" in unit or not primitive(unit):
            continue
        best = (score, length, unit)
    return best[1:] if best else None


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reads")
    parser.add_argument("--max-reads", type=int, default=200000, help="reads to search (the first ones)")
    parser.add_argument("--min-unit", type=int, default=5)
    parser.add_argument("--max-unit", type=int, default=12)
    parser.add_argument("--min-run", type=int, default=300, help="shortest tandem run (bp) that counts")
    parser.add_argument("--min-same", type=float, default=0.7, help="share of bases in a run that repeat")
    parser.add_argument("--slack", type=int, default=50, help="bp between the read end and the run that are allowed")
    parser.add_argument("--scan", type=int, default=3000, help="bp of each read end searched for the run")
    parser.add_argument("--min-ends", type=int, default=5, help="read ends needed to report a repeat")
    parser.add_argument("--min-strand", type=float, default=0.8, help="share of those read ends on one strand")
    parser.add_argument("--out-prefix", default="telomere_motif")
    args = parser.parse_args()

    forms = collections.defaultdict(collections.Counter)  # repeat -> {unit as read from the read end inwards: ends}
    runs = collections.defaultdict(list)  # repeat -> run lengths
    inside = collections.Counter()  # repeat -> reads with the array at both ends
    reads = ends = 0
    for seq in records(args.reads):
        if reads >= args.max_reads:
            break
        reads += 1
        if len(seq) < args.min_run:
            continue
        ends += 2
        hits = []
        for outer_in in (seq, revcomp(seq)):  # the 5' start, then the 3' end, each read from the end inwards
            hit = end_run(outer_in, args)
            if hit:
                form = canonical(hit[1])
                key = min(form, canonical(revcomp(hit[1])))
                hits.append((key, form, hit[0]))
        if len(hits) == 2 and hits[0][0] == hits[1][0]:
            inside[hits[0][0]] += 1
            continue
        for key, form, length in hits:
            if form == canonical(revcomp(form)):
                continue  # a repeat that is its own reverse complement has no G-rich strand
            forms[key][form] += 1
            runs[key].append(length)

    rows = []
    for key, counter in forms.items():
        (top, a), *rest = counter.most_common() + [("", 0)]
        b = sum(n for _, n in rest)
        motif = g_rich_rotation(revcomp(top))
        rows.append((a - b, motif, a + b, a / (a + b), statistics.median(runs[key]), inside[key]))
    rows.sort(key=lambda r: (-r[0], r[1]))

    with open(f"{args.out_prefix}.candidates.tsv", "w") as out:
        out.write("repeat\tscore\tread_ends\tshare_same_strand\tshare_of_all_read_ends\tmedian_run_bp\treads_inside_array\n")
        for score, motif, n, strand, median_run, n_inside in rows:
            out.write(f"{motif}\t{score}\t{n}\t{strand:.3f}\t{n / ends if ends else 0:.5f}\t{median_run:.0f}\t{n_inside}\n")

    ok = rows and rows[0][2] >= args.min_ends and rows[0][3] >= args.min_strand
    with open(f"{args.out_prefix}.txt", "w") as out:
        out.write((rows[0][1] if ok else "") + "\n")
    if ok:
        score, motif, n, strand, median_run, _ = rows[0]
        print(f"{reads} reads searched; telomere repeat: {motif} at {n} read ends, {strand:.0%} on one strand (median run {median_run:.0f} bp)")
    elif rows:
        print(f"{reads} reads searched; no telomere repeat: the best candidate, {rows[0][1]}, is at {rows[0][2]} read ends, {rows[0][3]:.0%} on one strand")
    else:
        print(f"{reads} reads searched; no tandem run of {args.min_unit}-{args.max_unit} bp units at read ends")


if __name__ == "__main__":
    main()
