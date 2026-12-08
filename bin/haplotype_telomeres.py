#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""HiFi-resolved evidence for fusions: telomere arrays inside contigs of either haplotype, and the capped hap1 ends that
Hi-C links, looked up in hap2. An array inside a hap2 contig whose two flanks align to two different capped hap1 ends is a
fusion assembled through on one homologue, with the other homologue unfused (hap1).
Inputs: telomere BEDs from contig_telomeres.py for hap1 and hap2; minimap2 PAF of hap2 contigs (query) on hap1 (target);
junctions.tsv from junction_test.py (capped pairs); hap1 contig -> old chromosome BED (optional).
Usage: python3 haplotype_telomeres.py hap1.telomeres.bed hap2.telomeres.bed hap2_vs_hap1.paf junctions.tsv
       [--oldchr contigs.oldchr.bed] [--prefix haplotype_telomeres]
Output: <prefix>.internal_arrays.tsv, <prefix>.capped_pairs.tsv, summary on stdout
"""
import argparse, collections
ap = argparse.ArgumentParser(); ap.add_argument("tel1"); ap.add_argument("tel2"); ap.add_argument("paf"); ap.add_argument("junctions")
ap.add_argument("--oldchr"); ap.add_argument("--prefix", default="haplotype_telomeres")
ap.add_argument("--flank", type=int, default=500000); ap.add_argument("--end-zone", type=int, default=1000000)
a = ap.parse_args()
def tel(fn):
    arrays, capped = [], set()
    for l in open(fn):
        f = l.rstrip("\n").split("\t")
        s, e = int(f[1]), int(f[2])
        if f[3] in ("internal", "internal_at_gap") and e - s >= 2000: arrays.append((f[0], s, e, "G" if f[5] == "+" else "C"))
        if (f[3], f[5]) in (("left_end", "-"), ("right_end", "+")): capped.add((f[0], "L" if f[3] == "left_end" else "R"))
    return arrays, capped
arr1, cap1 = tel(a.tel1); arr2, cap2 = tel(a.tel2)
old = collections.defaultdict(collections.Counter)
if a.oldchr:
    for l in open(a.oldchr):
        f = l.split("\t"); old[f[0]][f[3]] += int(f[2]) - int(f[1])
oldlab = lambda c: old[c].most_common(1)[0][0] if old[c] else "-"
blocks, qlen, tlen = collections.defaultdict(list), {}, {}
for l in open(a.paf):
    f = l.rstrip("\n").split("\t")
    if len(f) < 12 or "tp:A:P" not in f[12:] or int(f[11]) < 5 or int(f[3]) - int(f[2]) < 10000: continue
    qlen[f[0]], tlen[f[5]] = int(f[1]), int(f[6])
    blocks[f[0]].append((int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8])))
def proj(b, x):  # hap2 position x (clamped into block b) on hap1
    qs, qe, st, t, ts, te = b; x = min(max(x, qs), qe)
    return min(max(ts + (x - qs) if st == "+" else te - (x - qs), ts), te)
def flank(q, s, e, anchor):
    """hap1 contig with most aligned bp in hap2 interval [s, e), the hap1 range it covers, and which hap1 end (if any)
    lies at the anchor (the flank's side next to the array): (contig, start, end, strand, end label)"""
    bp, rng, near = collections.Counter(), {}, {}
    for b in blocks.get(q, ()):
        qs, qe, st, t, ts, te = b
        ov = min(qe, e) - max(qs, s)
        if ov <= 0: continue
        x0, x1 = sorted((proj(b, max(qs, s)), proj(b, min(qe, e))))
        bp[t] += ov; r = rng.get(t, [x0, x1, 0]); rng[t] = [min(r[0], x0), max(r[1], x1), r[2] + (ov if st == "+" else -ov)]
        dist = 0 if qs <= anchor <= qe else min(abs(anchor - qs), abs(anchor - qe))
        if t not in near or dist < near[t][0]: near[t] = (dist, proj(b, anchor))
    if not bp: return None
    t = bp.most_common(1)[0][0]; ts, te, sgn = rng[t]; ap_ = near[t][1]
    end = "L" if ap_ < 100000 else "R" if ap_ > tlen[t] - 100000 else ""
    return t, ts, te, "+" if sgn >= 0 else "-", end, bp[t]
fl = lambda x: (f"{x[0]}:{x[1]/1e6:.2f}-{x[2]/1e6:.2f}({x[3]}){' ' + x[4] + ' end' if x[4] else ''}"
                f"{' capped' if x[4] and (x[0], x[4]) in cap1 else ''} [{oldlab(x[0])}; {x[5] // 1000} kb aligned]") if x else "-"
nfus = 0
with open(f"{a.prefix}.internal_arrays.tsv", "w") as fh:
    fh.write("haplotype\tcontig\tstart_Mb\tsize_kb\tkb_to_contig_ends\trich_strand\tleft_flank_on_hap1\tright_flank_on_hap1\treading\n")
    for c, s, e, st in arr1:
        fh.write(f"hap1\t{c}\t{s/1e6:.3f}\t{(e-s)/1e3:.1f}\t{s//1000}/{(tlen.get(c, e) - e)//1000}\t{st}\t{c} [{oldlab(c)}]\t{c}\tinternal array in hap1 (same contig both sides)\n")
    for c, s, e, st in arr2:
        L, R = flank(c, max(0, s - a.flank), s, s), flank(c, e, e + a.flank, e)
        if L and R and L[0] != R[0]:
            capL, capR = bool(L[4]) and (L[0], L[4]) in cap1, bool(R[4]) and (R[0], R[4]) in cap1
            solid = min(L[5], R[5]) >= 50000 and min(s, qlen[c] - e) >= 50000
            if capL and capR and solid: reading = "FUSION in hap2: >= 50 kb on each side aligns to two capped hap1 ends"; nfus += 1
            elif capL and capR: reading = "two capped hap1 ends, but < 50 kb aligned on a side or array near the contig end (complex telomere?)"
            else: reading = "flanks on two hap1 contigs"
        elif L and R: reading = "flanks on one hap1 contig (array absent there?)"
        else: reading = "flank(s) not aligned to hap1"
        fh.write(f"hap2\t{c}\t{s/1e6:.3f}\t{(e-s)/1e3:.1f}\t{s//1000}/{(qlen.get(c, e) - e)//1000}\t{st}\t{fl(L)}\t{fl(R)}\t{reading}\n")
# capped pairs from the Hi-C test, looked up in hap2
pairs = []
for l in open(a.junctions):
    f = l.rstrip("\n").split("\t")
    if f[0] == "join" and f[1] == "mutual_best" and f[10] == "True" and f[11] == "True": pairs.append((f[2], f[3], f[4], f[5], f[14]))
near = lambda t, e, ts, te: (ts < a.end_zone) if e == "L" else (te > tlen.get(t, 0) - a.end_zone)
nspan = 0
with open(f"{a.prefix}.capped_pairs.tsv", "w") as fh:
    fh.write("contig_a\tend_a\tcontig_b\tend_b\tHi-C_verdict\told\thap2_contigs_at_a\thap2_contigs_at_b\thap2_contig_spanning_both\n")
    for c1, e1, c2, e2, v in pairs:
        at = {}
        for q, bl in blocks.items():
            for qs, qe, st, t, ts, te in bl:
                for c, e in ((c1, e1), (c2, e2)):
                    if t == c and near(t, e, ts, te): at.setdefault((c, e), {}).setdefault(q, [qlen[q], 1e18, 0]); r = at[(c, e)][q]; r[1] = min(r[1], qs); r[2] = max(r[2], qe)
        A, B = at.get((c1, e1), {}), at.get((c2, e2), {})
        both = sorted(set(A) & set(B)); nspan += bool(both)
        desc = lambda d: " ".join(f"{q}({r[1]/1e6:.2f}-{r[2]/1e6:.2f} of {r[0]/1e6:.2f})" for q, r in d.items()) or "-"
        span = "; ".join(f"{q}: a {A[q][1]/1e6:.2f}-{A[q][2]/1e6:.2f}, b {B[q][1]/1e6:.2f}-{B[q][2]/1e6:.2f}, telomere arrays between: "
                         + str(sum(1 for c, s, e, st in arr2 if c == q and min(A[q][2], B[q][2]) - 50000 <= s <= max(A[q][1], B[q][1]) + 50000))
                         for q in both) or "none"
        fh.write(f"{c1}\t{e1}\t{c2}\t{e2}\t{v}\t{oldlab(c1)}/{oldlab(c2)}\t{desc(A)}\t{desc(B)}\t{span}\n")
print(f"telomere arrays >= 2 kb inside contigs: hap1 {len(arr1)}, hap2 {len(arr2)}; fusions assembled through in hap2 "
      f"(>= 50 kb on each side aligned to two capped hap1 ends): {nfus}")
print(f"capped pairs linked by Hi-C: {len(pairs)}; with one hap2 contig covering both ends: {nspan}")
