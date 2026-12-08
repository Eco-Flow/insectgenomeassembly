#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Where the telomeric reads land on an assembly, and which of its telomere arrays they support.

Joins three files:
  reads.tsv  from telomere_satellite_reads.py: each read with >= 3 tandem copies of the telomere repeat, the bases before
             its first array (left_flank) and after its last (right_flank), and its class;
  PAF        the same reads aligned to the assembly (minimap2 -x map-hifi --secondary=no);
  BED        the assembly's telomere arrays, from contig_telomeres.py (kind: left_end, right_end, internal,
             internal_at_gap).

Each read's telomere stretch (from its first array to its last) is carried onto the assembly through the read's
alignment with the most matching bases. The line is extended past the aligned part, as aligners leave much of a tandem
repeat unaligned. The stretch then lands at one of:
  end_array       within --near bp of a telomere array at a sequence end;
  internal_array  within --near bp of a telomere array inside a sequence;
  sequence_end    no array near, but within --near bp of a sequence end: a telomere the assembly lacks there;
  inside          no array near, inside a sequence: an interstitial telomere the assembly lacks, or a misplaced read;
  unaligned       the read has no alignment of --min-aln bp or more.

Writes:
  <prefix>.anchors.tsv  one line per telomeric read: its class, where its telomere stretch lands, the nearest array
                        and the read's other alignments (a read that spans a fusion of two chromosome ends aligns to
                        both when the assembly keeps them apart);
  <prefix>.arrays.tsv   one line per telomere array of the assembly, with the telomeric reads that land at it (each
                        read counts once, at its nearest array), by class;
  <prefix>.classes.tsv  the reads of each class by where they land (also printed).

Usage: telomere_read_anchors.py reads.tsv reads.paf telomeres.bed --prefix out [--near 10000] [--min-aln 1000]
"""

import argparse
import collections

# The classes of telomere_satellite_reads.py, with a short name for the column headers
CLASSES = [
    ("telomere only", "telomere_only"),
    ("head-to-head junction (G then C), distinct flanks", "head_to_head"),
    ("head-to-head junction, palindromic read (artefact?)", "head_to_head_palindromic"),
    ("interstitial candidate (>=2 kb non-telomeric on both sides)", "interstitial"),
    ("satellite distal (beyond end)", "satellite_distal"),
    ("satellite proximal (subtelomeric)", "satellite_proximal"),
    ("satellite both sides", "satellite_both_sides"),
]
SHORT = dict(CLASSES)
PLACES = ["end_array", "internal_array", "sequence_end", "inside", "unaligned"]


def short(cls):
    return SHORT.get(cls, cls.replace(" ", "_"))


def read_table(path):
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            if line.strip():
                yield dict(zip(header, line.rstrip("\n").split("\t")))


def alignments(path, min_aln):
    """PAF lines of --min-aln bp or more, by read"""
    by_read = collections.defaultdict(list)
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12 or int(f[10]) < min_aln:
                continue
            by_read[f[0]].append(
                {
                    "qstart": int(f[2]),
                    "qend": int(f[3]),
                    "strand": f[4],
                    "seq": f[5],
                    "seq_len": int(f[6]),
                    "tstart": int(f[7]),
                    "tend": int(f[8]),
                    "matches": int(f[9]),
                }
            )
    return by_read


def project(aln, q):
    """position on the assembly of read position q, extended in a straight line past the aligned part"""
    if aln["strand"] == "+":
        if q <= aln["qstart"]:
            return aln["tstart"] - (aln["qstart"] - q)
        if q >= aln["qend"]:
            return aln["tend"] + (q - aln["qend"])
        return aln["tstart"] + (q - aln["qstart"])
    if q <= aln["qstart"]:
        return aln["tend"] + (aln["qstart"] - q)
    if q >= aln["qend"]:
        return aln["tstart"] - (q - aln["qend"])
    return aln["tend"] - (q - aln["qstart"])


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reads", help="<prefix>.reads.tsv from telomere_satellite_reads.py")
    parser.add_argument("paf", help="the telomeric reads aligned to the assembly")
    parser.add_argument("bed", help="the assembly's telomere arrays, from contig_telomeres.py --bed")
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--near", type=int, default=10000, help="bp between a read's telomere and an array or end")
    parser.add_argument("--min-aln", type=int, default=1000, help="shortest alignment used, bp")
    args = parser.parse_args()

    arrays = collections.defaultdict(list)
    with open(args.bed) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4:
                arrays[f[0]].append((int(f[1]), int(f[2]), f[3]))
    by_read = alignments(args.paf, args.min_aln)

    at_array = collections.defaultdict(collections.Counter)  # (seq, start, end) -> class -> reads
    summary = collections.defaultdict(collections.Counter)  # class -> place -> reads
    seen_classes = []
    with open(f"{args.prefix}.anchors.tsv", "w") as out:
        out.write(
            "read\tclass\ttelomere_bp\tsequence\ttelomere_start\ttelomere_end\tlands_at\t"
            "nearest_array\tnearest_array_kind\tdistance_bp\tother_alignments\n"
        )
        for row in read_table(args.reads):
            cls = short(row["class"])
            if cls not in seen_classes:
                seen_classes.append(cls)
            length = int(row["length"])
            lo, hi = int(row["left_flank"]), length - int(row["right_flank"])
            alns = sorted(by_read.get(row["read"], []), key=lambda a: -a["matches"])
            if not alns:
                summary[cls]["unaligned"] += 1
                out.write(f"{row['read']}\t{cls}\t{row['telomere_bp']}\t\t\t\tunaligned\t\t\t\t\n")
                continue
            best = alns[0]
            seq, seq_len = best["seq"], best["seq_len"]
            t0, t1 = sorted((project(best, lo), project(best, hi)))
            t0, t1 = max(0, min(t0, seq_len)), max(0, min(t1, seq_len))
            nearest, distance = None, None
            for start, end, kind in arrays.get(seq, []):
                d = max(0, start - t1, t0 - end)
                if distance is None or d < distance:
                    nearest, distance = (start, end, kind), d
            if nearest and distance <= args.near:
                place = "end_array" if nearest[2] in ("left_end", "right_end") else "internal_array"
                at_array[(seq, nearest[0], nearest[1])][cls] += 1
            elif t0 <= args.near or t1 >= seq_len - args.near:
                place = "sequence_end"
            else:
                place = "inside"
            summary[cls][place] += 1
            others = ",".join(f"{a['seq']}:{a['tstart']}-{a['tend']}({a['strand']})" for a in alns[1:])
            near_txt = f"{nearest[0]}-{nearest[1]}\t{nearest[2]}\t{distance}" if nearest else "\t\t"
            out.write(f"{row['read']}\t{cls}\t{row['telomere_bp']}\t{seq}\t{t0}\t{t1}\t{place}\t{near_txt}\t{others}\n")

    columns = [s for _, s in CLASSES] + [c for c in seen_classes if c not in SHORT.values()]
    with open(f"{args.prefix}.arrays.tsv", "w") as out:
        out.write("sequence\tstart\tend\tkind\tlength_bp\ttelomeric_reads\t" + "\t".join(columns) + "\n")
        for seq in arrays:
            for start, end, kind in arrays[seq]:
                counts = at_array[(seq, start, end)]
                cells = "\t".join(str(counts[c]) for c in columns)
                out.write(f"{seq}\t{start}\t{end}\t{kind}\t{end - start}\t{sum(counts.values())}\t{cells}\n")

    lines = ["class\treads\t" + "\t".join(PLACES)]
    for cls in seen_classes:
        counts = summary[cls]
        lines.append(f"{cls}\t{sum(counts.values())}\t" + "\t".join(str(counts[p]) for p in PLACES))
    with open(f"{args.prefix}.classes.tsv", "w") as out:
        out.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
