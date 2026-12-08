#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Are the unplaced contigs copies of sequence already in the chromosomes (a duplicated chromosome end, or a haplotig left
in hap1), or sequence the chromosomes lack? For each unplaced contig (or cut piece): the share of its non-satellite
sequence covered by alignments of >= --min-id identity to the placed contigs, their bp-weighted identity, and the placed
contig it matches best. Satellite is left out of the share because satellite arrays align everywhere.
Verdicts: satellite (< 20 kb outside satellite), copy (>= 80% covered), partly a copy (>= 30%), not in the chromosomes.
Usage: python3 unplaced_copies.py unplaced_vs_placed.paf unplaced.regions contigs.genome [--satellite s.bed]
       [--telomeres t.bed] [--min-id 0.95]
Output: table on stdout, summary on stderr
"""
import argparse, collections, re, sys
ap = argparse.ArgumentParser(); ap.add_argument("paf"); ap.add_argument("regions"); ap.add_argument("lengths")
ap.add_argument("--satellite"); ap.add_argument("--telomeres"); ap.add_argument("--min-id", type=float, default=0.95)
a = ap.parse_args()
clen = {l.split()[0]: int(l.split()[1]) for l in open(a.lengths) if l.strip()}
def span(name):  # samtools region name -> (contig, 0-based start, end)
    m = re.match(r"(.+):(\d+)-(\d+)$", name)
    return (m.group(1), int(m.group(2)) - 1, int(m.group(3))) if m and m.group(1) in clen else (name, 0, clen[name])
def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out
def overlap(iv, jv):
    return sum(max(0, min(e, f) - max(s, t)) for s, e in iv for t, f in jv)
sat = collections.defaultdict(list)
if a.satellite:
    for l in open(a.satellite):
        f = l.split(); sat[f[0]].append((int(f[1]), int(f[2])))
caps = collections.Counter()
if a.telomeres:
    for l in open(a.telomeres):
        f = l.rstrip("\n").split("\t")
        if (f[3], f[5]) in (("left_end", "-"), ("right_end", "+")): caps[(f[0], f[3][0].upper())] += 1
hits, ident, best = collections.defaultdict(list), collections.defaultdict(lambda: [0, 0]), collections.defaultdict(collections.Counter)
for l in open(a.paf):
    f = l.split("\t")
    if int(f[10]) == 0 or int(f[9]) / int(f[10]) < a.min_id: continue
    q, qs, qe, t = f[0], int(f[2]), int(f[3]), f[5]
    hits[q].append((qs, qe)); ident[q][0] += int(f[9]); ident[q][1] += int(f[10]); best[q][t] += qe - qs
print("unplaced\tlength\tsatellite_%\ttelomere_caps\tnon_satellite_kb\tcovered_%\tidentity_%\tbest_placed_contig\tverdict")
tally = collections.Counter(); bp = collections.Counter()
for r in (l.split()[0] for l in open(a.regions) if l.strip()):
    c, s, e = span(r); L = e - s
    sv = merge([(max(x, s) - s, min(y, e) - s) for x, y in sat[c] if min(y, e) > max(x, s)])
    satbp = sum(y - x for x, y in sv); nonsat = L - satbp
    cov = merge(hits[r]); covered = sum(y - x for x, y in cov) - overlap(cov, sv)
    share = covered / nonsat if nonsat else 0
    ncap = (caps[(c, "L")] > 0 and s == 0) + (caps[(c, "R")] > 0 and e == clen[c])
    v = "satellite" if nonsat < 20000 else "copy" if share >= 0.8 else "partly a copy" if share >= 0.3 else "not in the chromosomes"
    tally[v] += 1; bp[v] += L
    idn = f"{100 * ident[r][0] / ident[r][1]:.1f}" if ident[r][1] else "NA"
    b = best[r].most_common(1)[0][0] if best[r] else ""
    print(f"{r}\t{L}\t{100 * satbp / L:.0f}\t{ncap}\t{nonsat / 1000:.0f}\t{100 * share:.0f}\t{idn}\t{b}\t{v}")
print("; ".join(f"{v}: {tally[v]} ({bp[v] / 1e6:.1f} Mb)" for v in ("copy", "partly a copy", "not in the chromosomes", "satellite")),
      file=sys.stderr)
