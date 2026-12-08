#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Rescue sequence that hap1 lacks but hap2 has (step 7), so that genes in the old assembly are not lost.
hifiasm sometimes leaves a block out of hap1 although both chromosome copies carry it. hap1 then has contig ends on both
sides of the block, and hap2 has the block and both flanks in one contig (28 Oct 2026: 263 kb with 33 V2 genes in chr37).
Rules, on hap2 contigs aligned to the named hap1 assembly (minimap2 -x asm5 --secondary=no):
  candidate    a stretch of a hap2 contig of >= 10 kb between two anchors (alignments >= 10 kb at MAPQ 60), or between
               an anchor and the contig end, at least half of which aligns nowhere in the assembly
  both copies  the median read count of its 21-mers is at the homozygous peak (0.75-1.5 x the peak in reads.hist), so it
               is on both chromosome copies and hap1 should have it. hap2-only alleles sit at the heterozygous peak;
               repeats and the mitogenome sit above 1.5 x. Both are left out
  satellite    under half of it is 296-bp satellite (12-mers): hifiasm can't phase satellite, and hap2 holds a lot of it
               (--satellite none, for species without a satellite rule: this test is skipped)
  once         a candidate that shares >= 50% of its 21-mers with one already rescued is a copy and is left out
Placement:
  fill         both anchors in one chromosome, collinear, around a gap, with <= 20 kb of hap1 sequence between them: the
               hap2 stretch replaces everything between the two alignments (the gap and those few kb of hap1 contig end)
  unloc        otherwise, anchors in one chromosome or its unlocalized pieces: a new chrNN_unloc_N
  unplaced     no anchors, or anchors in two chromosomes: a new unplaced_NNN
  inside       anchors collinear in a chromosome with no gap between: hap2 has an insertion there; reported, not used
Usage: python3 hap2_rescue.py find --paf hap2_vs_hap1.paf --hap2 hap2.fa --agp hap1.agp --out rescue
         -> rescue.candidates.tsv, rescue.candidates.fa (then meryl count, intersect with reads.meryl, print)
       python3 hap2_rescue.py apply --asm hap1.fa --agp hap1.agp --names hap1.names.tsv --hap2 hap2.fa
         --candidates rescue.candidates.tsv --kmers rescue_reads.txt --hist reads.hist --satellite satellite.fa --out Bjuncea_v2
         -> Bjuncea_v2.fa, .agp, .names.tsv, and rescue.log.tsv (every candidate, its evidence and the decision)
"""
import argparse, collections, re, statistics
ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["find", "apply"])
for o in ("--paf", "--hap2", "--agp", "--asm", "--names", "--candidates", "--kmers", "--hist", "--satellite", "--out"):
    ap.add_argument(o)
a = ap.parse_args()
K, MIN_SEG, ANCHOR, MQ, MAX_HAP1 = 21, 10000, 10000, 60, 20000
comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
rc = lambda s: s.translate(comp)[::-1]

def fasta(fn):
    seqs, name, buf = {}, None, []
    for line in open(fn):
        if line.startswith(">"):
            if name: seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else: buf.append(line.strip())
    if name: seqs[name] = "".join(buf)
    return seqs

def agp(fn):
    """header lines, and sequence -> its AGP lines (split into fields) in order"""
    head, parts = [], {}
    for line in open(fn):
        if line.startswith("#"): head.append(line); continue
        f = line.rstrip("\n").split("\t"); parts.setdefault(f[0], []).append(f)
    return head, parts

if a.mode == "find":
    _, parts = agp(a.agp)
    gaps = {n: [(int(f[1]) - 1, int(f[2])) for f in ps if f[4] in ("N", "U")] for n, ps in parts.items()}
    alns = collections.defaultdict(list)                  # hap2 contig -> (qs, qe, strand, target, ts, te, mapq)
    for line in open(a.paf):
        f = line.split("\t")
        alns[f[0]].append((int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[11])))

    def covered(al, s, e):
        tot, cur = 0, None
        for x, y in sorted((max(qs, s), min(qe, e)) for qs, qe, *_ in al if qe - qs >= 1000 and qe > s and qs < e):
            if cur and x <= cur[1]: cur[1] = max(cur[1], y)
            else: tot += cur[1] - cur[0] if cur else 0; cur = [x, y]
        return tot + (cur[1] - cur[0] if cur else 0)

    def placement(p, n):
        """-> placement, sequence, x, y, strand, hap1 bp between the anchors, note"""
        if p and n and p[3] == n[3] and p[2] == n[2] and re.fullmatch(r"chr\d+", p[3]):
            t, st = p[3], p[2]
            x, y = (p[5], n[4]) if st == "+" else (n[5], p[4])
            gap = sum(max(0, min(ge, y) - max(gs, x)) for gs, ge in gaps.get(t, ())) if x < y else 0
            h1 = max(0, y - x) - gap
            if gap and h1 <= MAX_HAP1: return "fill", t, x, y, st, h1, f"{gap} bp of gap between the anchors"
            if not gap and abs(y - x) <= MAX_HAP1: return "inside", t, x, y, st, h1, "no gap between the anchors"
        home = sorted({re.sub(r"_unloc_\d+$", "", x[3]) for x in (p, n) if x and re.match(r"chr\d+", x[3])})
        if len(home) == 1: return "unloc", home[0], "", "", "", "", "anchored in one chromosome, not at a gap"
        return "unplaced", ",".join(home), "", "", "", "", "anchors in two chromosomes" if home else "no anchor in a chromosome"

    anc = lambda x: f"{x[3]}:{x[4]}-{x[5]}({x[2]})" if x else "-"
    i = 0
    with open(f"{a.out}.candidates.tsv", "w") as tsv, open(f"{a.out}.candidates.fa", "w") as fa:
        tsv.write("id\thap2_contig\tstart\tend\tlength\tnot_in_assembly_bp\tplacement\tsequence\tx\ty\tstrand\t"
                  "hap1_bp_between\tleft_anchor\tright_anchor\tnote\n")
        for q, seq in fasta(a.hap2).items():
            al = alns.get(q, [])
            anchors = sorted(x for x in al if x[1] - x[0] >= ANCHOR and x[6] >= MQ)
            for p, n in zip([None] + anchors, anchors + [None]):
                s, e = (p[1] if p else 0), (n[0] if n else len(seq))
                if e - s < MIN_SEG: continue
                absent = (e - s) - covered(al, s, e)
                if absent < MIN_SEG or absent < (e - s) / 2: continue
                i += 1; pl = placement(p, n)
                tsv.write("\t".join(map(str, [f"r{i:04d}", q, s, e, e - s, absent, *pl[:6], anc(p), anc(n), pl[6]])) + "\n")
                fa.write(f">r{i:04d}\n{seq[s:e]}\n")
    print(f"{i} candidate stretches of hap2 not in the assembly")

else:
    # homozygous peak of the read k-mer spectrum (as in genome_size_from_hist.py)
    h = {int(f[0]): int(f[1]) for f in (l.split() for l in open(a.hist)) if len(f) >= 2 and f[0].isdigit()}
    sm = lambda c: sum(h.get(c + d, 0) for d in range(-2, 3)) / 5
    xs = sorted(h)
    trough = next(c for c in xs[2:] if sm(c) <= sm(c + 1) and sm(c) <= sm(c - 1))
    top = max(sm(x) for x in xs if x > trough)
    peaks = sorted((c for c in xs if trough < c < 2000 and sm(c) >= sm(c - 1) and sm(c) > sm(c + 1) and sm(c) > 0.05 * top),
                   key=sm, reverse=True)[:2]
    hom = max(peaks) if len(peaks) == 2 and 1.7 < max(peaks) / min(peaks) < 2.3 else peaks[0]
    lo, hi = 0.75 * hom, 1.5 * hom

    cnt = {}
    for line in open(a.kmers):
        f = line.split()
        if len(f) >= 2: m = f[0].upper(); cnt[min(m, rc(m))] = int(f[1])
    mono = "" if a.satellite in (None, "none") else \
        "".join(l.strip() for l in open(a.satellite) if not l.startswith(">")).upper()
    circ = mono + mono[:11]; SK = {circ[i:i + 12] for i in range(len(mono))}; SK |= {rc(x) for x in SK}

    def kmers(s):
        r, L = rc(s), len(s)
        return [min(s[j:j + K], r[L - j - K:L - j]) for j in range(L - K + 1)]
    def satfrac(s):
        cov = bytearray(len(s))
        for j in range(len(s) - 11):
            if s[j:j + 12] in SK: cov[j:j + 12] = b"\1" * 12
        n = len(s) - s.count("N")
        return sum(cov) / n if n else 0

    cseq = fasta(a.candidates.replace(".candidates.tsv", ".candidates.fa"))
    lines = [l.rstrip("\n").split("\t") for l in open(a.candidates)]
    rows = [dict(zip(lines[0], f)) for f in lines[1:]]
    def decide(r, why, reason): r["decision"], r["why"], r["reason"] = ("use" if why == "use" else "not used"), why, reason
    for r in rows:
        s = cseq[r["id"]].upper(); km = [m for m in kmers(s) if "N" not in m]
        c = [cnt.get(m, 0) for m in km]
        r["median_read_count"] = md = statistics.median(c) if c else 0
        r["kmers_not_in_reads_%"] = f"{100 * c.count(0) / len(c):.1f}" if c else "NA"
        r["satellite_%"] = f"{100 * satfrac(s):.1f}"
        if r["placement"] == "inside": decide(r, "inside", "insertion inside a hap1 contig")
        elif md < lo: decide(r, "one copy", f"read count {md} < {lo:.0f}: on one chromosome copy only (a hap2 allele)")
        elif md > hi: decide(r, "repeat", f"read count {md} > {hi:.0f}: repeat or organelle")
        elif float(r["satellite_%"]) >= 50: decide(r, "satellite", "mostly satellite")
        else: decide(r, "use", f"read count {md} at the homozygous peak ({hom}x): on both chromosome copies")
        r["_km"] = km
    # once: fills first, then unlocalized, then unplaced, longest first
    order = {"fill": 0, "unloc": 1, "unplaced": 2}
    kept = set()
    for r in sorted((r for r in rows if r["decision"] == "use"), key=lambda r: (order[r["placement"]], -int(r["length"]))):
        sample = r["_km"][::10]
        if sample and sum(m in kept for m in sample) >= len(sample) / 2:
            decide(r, "copy", "copy of a stretch already rescued")
        else: kept.update(r["_km"])

    head, parts = agp(a.agp); seqs = fasta(a.asm); h2 = fasta(a.hap2)
    names = [l.rstrip("\n").split("\t") for l in open(a.names)]

    def cut(f, x, y):
        """the part of AGP line f at object positions [x, y) (0-based)"""
        s, g = int(f[1]) - 1, f[:]
        if f[4] in ("N", "U"): g[5] = str(y - x)
        elif f[8] == "-": ce = int(f[7]); g[6], g[7] = str(ce - (y - 1 - s)), str(ce - (x - s))
        else: cb = int(f[6]); g[6], g[7] = str(cb + (x - s)), str(cb + (y - s) - 1)
        return g
    def splice(ps, x, y, w):
        before, after = [], []
        for f in ps:
            s, e = int(f[1]) - 1, int(f[2])
            if e <= x: before.append(f)
            elif s >= y: after.append(f)
            else:
                if s < x: before.append(cut(f, s, x))
                if e > y: after.append(cut(f, y, e))
        out, pos = before + [w] + after, 0
        for k, f in enumerate(out, 1):
            L = int(f[7]) - int(f[6]) + 1 if f[4] == "W" else int(f[5])
            f[1], f[2], f[3] = str(pos + 1), str(pos + L), str(k); pos += L
        return out

    used = [r for r in rows if r["decision"] == "use"]
    done = collections.defaultdict(list)
    for r in sorted((r for r in used if r["placement"] == "fill"), key=lambda r: -int(r["x"])):
        t, x, y, q, s, e = r["sequence"], int(r["x"]), int(r["y"]), r["hap2_contig"], int(r["start"]), int(r["end"])
        if any(x < y2 and x2 < y for x2, y2 in done[t]):
            decide(r, "overlap", "overlaps another fill"); continue
        piece = h2[q][s:e] if r["strand"] == "+" else rc(h2[q][s:e])
        seqs[t] = seqs[t][:x] + piece + seqs[t][y:]
        parts[t] = splice(parts[t], x, y, [t, "0", "0", "0", "W", q, str(s + 1), str(e), r["strand"]])
        done[t].append((x, y)); r["new_location"] = f"{t}:{x + 1}-{x + e - s}"
    k = collections.Counter()
    for n in seqs:
        m = re.fullmatch(r"(chr\d+)_unloc_(\d+)", n)
        if m: k[m.group(1)] = max(k[m.group(1)], int(m.group(2)))
    nu = max([int(n.split("_")[1]) for n in seqs if re.fullmatch(r"unplaced_\d+", n)] or [0])
    for r in sorted((r for r in used if r["placement"] != "fill"), key=lambda r: (order[r["placement"]], -int(r["length"]))):
        q, s, e = r["hap2_contig"], int(r["start"]), int(r["end"])
        if r["placement"] == "unloc": c = r["sequence"]; k[c] += 1; n = f"{c}_unloc_{k[c]}"
        else: nu += 1; n = f"unplaced_{nu:03d}"
        seqs[n] = h2[q][s:e]; parts[n] = [[n, "1", str(e - s), "1", "W", q, str(s + 1), str(e), "+"]]
        names.append([n, f"{q}:{s + 1}-{e} (hap2)", str(e - s)]); r["new_location"] = n

    with open(f"{a.out}.fa", "w") as fh:
        for n, s in seqs.items(): fh.write(f">{n}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
    with open(f"{a.out}.agp", "w") as fh:
        fh.writelines(head)
        for ps in parts.values(): fh.writelines("\t".join(f) + "\n" for f in ps)
    with open(f"{a.out}.names.tsv", "w") as fh:
        for f in names:
            if f[0] in seqs: f[2] = str(len(seqs[f[0]]))
            fh.write("\t".join(f) + "\n")
    cols = ["id", "hap2_contig", "start", "end", "length", "not_in_assembly_bp", "placement", "sequence", "left_anchor",
            "right_anchor", "hap1_bp_between", "median_read_count", "kmers_not_in_reads_%", "satellite_%", "decision", "reason",
            "new_location", "note"]
    with open(a.candidates.replace(".candidates.tsv", ".log.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows: fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    used = [r for r in rows if r["decision"] == "use"]
    kb = lambda p: sum(int(r["length"]) for r in used if r["placement"] == p) / 1e3
    n = lambda p: sum(r["placement"] == p for r in used)
    print(f"homozygous peak {hom}x (rescue range {lo:.0f}-{hi:.0f}x); {len(rows)} candidates, {len(used)} rescued: "
          f"{n('fill')} gaps filled ({kb('fill'):.0f} kb), {n('unloc')} unlocalized ({kb('unloc'):.0f} kb), "
          f"{n('unplaced')} unplaced ({kb('unplaced'):.0f} kb)")
    for why, c in collections.Counter(r["why"] for r in rows if r["decision"] != "use").most_common():
        print(f"  not used, {why}: {c} ({sum(int(r['length']) for r in rows if r['why'] == why) / 1e3:.0f} kb)")
