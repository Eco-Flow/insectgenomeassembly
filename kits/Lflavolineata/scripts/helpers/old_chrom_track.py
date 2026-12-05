"""Where the new contigs sit in the old assembly: a guide for curation (the Hi-C map decides; the old map has known errors).
Input: minimap2 PAF of the contigs (query) against the old assembly (target); optionally the YaHS AGP.
Each contig is assigned to the old sequence it aligns to most (primary chains, MAPQ >= 10, >= 10 kb).
Old sequences >= 1 Mb are the old chromosomes; HiC_scaffold_N is labelled oldN.
Usage: python3 old_chrom_track.py contigs_vs_old.paf [--agp yahs_scaffolds_final.agp] [--bed contigs.oldchr.bed] [--prefix old_vs_new]
Output: <prefix>.old_chromosomes.tsv  each old chromosome: the contigs on it, in order, with orientation
        <prefix>.contigs_spanning.tsv  contigs with >= 200 kb on each of two or more old chromosomes (and where)
        <prefix>.yahs_scaffolds.tsv    each YaHS scaffold >= 1 Mb: the old chromosomes of its contigs, in order
        --bed: aligned blocks on the contigs, named by old chromosome (convert with jbat_tracks.py)
"""
import sys, re, argparse, collections
ap = argparse.ArgumentParser(); ap.add_argument("paf"); ap.add_argument("--agp"); ap.add_argument("--bed")
ap.add_argument("--prefix", default="old_vs_new"); ap.add_argument("--old-min", type=int, default=1000000)
ap.add_argument("--min-block", type=int, default=10000); ap.add_argument("--min-mapq", type=int, default=10)
a = ap.parse_args()
def lab(t):
    m = re.fullmatch(r"HiC_scaffold_(\d+)", t)
    return f"old{m.group(1)}" if m else t
qlen, tlen, blocks = {}, {}, collections.defaultdict(list)
for line in open(a.paf):
    f = line.rstrip("\n").split("\t")
    if len(f) < 12 or "tp:A:P" not in f[12:]: continue
    q, ql, qs, qe, st, t, tl, ts, te, mq = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]), int(f[7]), int(f[8]), int(f[11])
    qlen[q], tlen[t] = ql, tl
    if mq >= a.min_mapq and qe - qs >= a.min_block: blocks[q].append((qs, qe, t, ts, te, st))
chrom = lambda t: tlen[t] >= a.old_min
# per contig: bp on each old sequence, position along it, orientation
best = {}
for q, bl in blocks.items():
    bp, pos, fwd = collections.Counter(), collections.Counter(), collections.Counter()
    for qs, qe, t, ts, te, st in bl:
        n = qe - qs; bp[t] += n; pos[t] += n * (ts + te) / 2; fwd[t] += n if st == "+" else -n
    t = bp.most_common(1)[0][0]
    best[q] = (t, bp[t], bp[t] / sum(bp.values()), pos[t] / bp[t], "+" if fwd[t] >= 0 else "-", bp)
with open(f"{a.prefix}.old_chromosomes.tsv", "w") as fh:
    fh.write("old\tname\tlength_Mb\tcovered_by_contigs_%\tcontigs_>=50kb\tcontigs_in_order(orientation,Mb)\n")
    for t in sorted((t for t in tlen if chrom(t)), key=lambda t: -tlen[t]):
        on = sorted((b[3], q, b[4]) for q, b in best.items() if b[0] == t and b[1] >= 50000)
        cov = sum(b[5][t] for b in best.values()) / tlen[t] * 100
        fh.write(f"{lab(t)}\t{t}\t{tlen[t]/1e6:.2f}\t{cov:.0f}\t{len(on)}\t"
                 + " ".join(f"{q}({s},{qlen[q]/1e6:.2f})" for _, q, s in on) + "\n")
span = 0
with open(f"{a.prefix}.contigs_spanning.tsv", "w") as fh:
    fh.write("contig\tlength_Mb\told\taligned_Mb\tcontig_range_Mb\told_range_Mb\told_length_Mb\n")
    for q in sorted(best, key=lambda q: -qlen[q]):
        olds = [t for t, n in best[q][5].items() if chrom(t) and n >= 200000]
        if len(olds) < 2: continue
        span += 1
        for t in sorted(olds, key=lambda t: min(b[0] for b in blocks[q] if b[2] == t)):
            bt = [b for b in blocks[q] if b[2] == t]
            fh.write(f"{q}\t{qlen[q]/1e6:.2f}\t{lab(t)}\t{best[q][5][t]/1e6:.2f}\t{min(b[0] for b in bt)/1e6:.2f}-{max(b[1] for b in bt)/1e6:.2f}"
                     f"\t{min(b[3] for b in bt)/1e6:.2f}-{max(b[4] for b in bt)/1e6:.2f}\t{tlen[t]/1e6:.2f}\n")
if a.bed:
    with open(a.bed, "w") as fh:
        for q, bl in blocks.items():
            for t in {b[2] for b in bl}:
                merged = []
                for qs, qe, _, ts, te, st in sorted(b for b in bl if b[2] == t):
                    n = (qe - qs) if st == "+" else -(qe - qs)
                    if merged and qs <= merged[-1][1] + 100000: merged[-1][1] = max(merged[-1][1], qe); merged[-1][2] += n
                    else: merged.append([qs, qe, n])
                for s, e, n in merged:
                    fh.write(f"{q}\t{s}\t{e}\t{lab(t) if chrom(t) else 'old_unplaced'}\t0\t{'+' if n >= 0 else '-'}\n")
mixed = nscaf = 0
if a.agp:
    scaf = collections.defaultdict(list); slen = collections.Counter()
    for line in open(a.agp):
        f = line.rstrip("\n").split("\t")
        if line.startswith("#") or len(f) < 9: continue
        slen[f[0]] = max(slen[f[0]], int(f[2]))
        if f[4] == "W": scaf[f[0]].append((f[5], int(f[7]) - int(f[6]) + 1, f[8]))
    with open(f"{a.prefix}.yahs_scaffolds.tsv", "w") as fh:
        fh.write("scaffold\tlength_Mb\tcontigs\told_chromosomes_in_order\tmixed\n")
        for s in sorted(slen, key=lambda s: -slen[s]):
            if slen[s] < 1000000: continue
            nscaf += 1
            olds = [lab(best[c][0]) if chrom(best[c][0]) else "old_unplaced" for c, n, _ in scaf[s] if n >= 100000 and c in best]
            big = {lab(best[c][0]) for c, n, _ in scaf[s] if n >= 200000 and c in best and chrom(best[c][0])}
            path = [o for i, o in enumerate(olds) if i == 0 or o != olds[i - 1]]
            mixed += len(big) > 1
            fh.write(f"{s}\t{slen[s]/1e6:.2f}\t{len(scaf[s])}\t{' '.join(path)}\t{'MIXED' if len(big) > 1 else ''}\n")
nchr = sum(chrom(t) for t in tlen)
print(f"old chromosomes (>= {a.old_min/1e6:g} Mb) hit: {nchr}; contigs aligned: {len(best)}; "
      f"contigs with >= 200 kb on two or more old chromosomes: {span}"
      + (f"; YaHS scaffolds >= 1 Mb: {nscaf}, of which mixing old chromosomes: {mixed}" if a.agp else ""))
