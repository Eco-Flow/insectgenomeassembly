#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Convert BED files on contigs to Juicebox Assembly Tools coordinates (one chromosome called "assembly"),
following the order and orientation in a .assembly file (YaHS out_JBAT.assembly or an edited review file).
YaHS renames the pieces in out_JBAT.assembly (ctg00000001.1, ...); out_JBAT.liftover.agp, found next to it, maps
them back to contig coordinates. Without that file, the .assembly names are taken to be the contig names.
Also writes a contig track (one interval per piece, named contig:start-end) so curators can see contig boundaries.
Usage: python3 jbat_tracks.py out_JBAT.assembly a.bed [b.bed ...] --out-prefix JBAT [--liftover out_JBAT.liftover.agp]
Output: JBAT.<name of each input>.bed and JBAT.contigs.bed
Pieces cut in JBAT or by auto_curate.py (ctg:::fragment_1, ...:::debris) are placed on their contig from the header order:
each fragment starts where the previous fragment of the same piece ended.
"""
import sys, argparse, os, collections
ap = argparse.ArgumentParser(); ap.add_argument("assembly"); ap.add_argument("beds", nargs="+")
ap.add_argument("--out-prefix", default="JBAT"); ap.add_argument("--liftover")
a = ap.parse_args()
lift = a.liftover or a.assembly.rsplit(".assembly", 1)[0] + ".liftover.agp"
frag, order, hdr = {}, [], []
for line in open(a.assembly):
    if line.startswith(">"):
        name, idx, length = line[1:].split(); frag[int(idx)] = (name, int(length)); hdr.append((name, int(length)))
    elif line.strip(): order.extend(int(x) for x in line.split())
place, off = {}, 0
for x in order:
    name, length = frag[abs(x)]
    place[name] = (off, length, x < 0); off += length
# piece -> (contig, 0-based start on contig); contig -> [(start, end, piece)]
base = {}
if os.path.exists(lift):
    for line in open(lift):
        f = line.rstrip("\n").split("\t")
        if line.startswith("#") or len(f) < 9 or f[4] != "W": continue
        base[f[0]] = (f[5], int(f[6]) - 1)
    print("piece names from", lift)
src, pieces, done = {}, collections.defaultdict(list), collections.Counter()
for name, length in hdr:
    b = name.split(":::")[0]; c, s0 = base.get(b, (b, 0))
    s = s0 + done[b]; done[b] += length
    src[name] = (c, s); pieces[c].append((s, s + length, name))
with open(f"{a.out_prefix}.contigs.bed", "w") as fh:
    for name, (o, length, rev) in sorted(place.items(), key=lambda kv: kv[1][0]):
        c, s0 = src.get(name, (name, 0))
        fh.write(f"assembly\t{o}\t{o+length}\t{c}:{s0+1}-{s0+length}\t0\t{'-' if rev else '+'}\n")
for bed in a.beds:
    out = f"{a.out_prefix}.{os.path.basename(bed).rsplit('.bed', 1)[0]}.bed"
    n_in = n_out = 0
    with open(out, "w") as fh:
        for line in open(bed):
            f = line.rstrip("\n").split("\t")
            if len(f) < 3: continue
            n_in += 1
            for p0, p1, name in pieces.get(f[0], ()):
                s, e = max(int(f[1]), p0), min(int(f[2]), p1)
                if s >= e or name not in place: continue
                o, length, rev = place[name]; s, e = s - p0, e - p0
                if rev: s, e = length - e, length - s
                strand = f[5] if len(f) > 5 else "."
                if rev and strand in ("+", "-"): strand = "-" if strand == "+" else "+"
                fh.write(f"assembly\t{o+s}\t{o+e}\t{f[3] if len(f) > 3 else '.'}\t0\t{strand}\n"); n_out += 1
    print("wrote", out, f"({n_out} intervals from {n_in})")
    if n_in and not n_out: print("  WARNING: no BED sequence names matched the assembly", file=sys.stderr)
