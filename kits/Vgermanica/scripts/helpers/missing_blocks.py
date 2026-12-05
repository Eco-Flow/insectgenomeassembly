"""Where are the V2 genes that Liftoff could not place? (step 8b, a check that changes nothing)
bed     clusters of >= 5 unmapped genes, each within 100 kb of the next, on the old assembly. Writes <out>.bed (old
        scaffold, block start, end, name, unmapped genes, all V2 genes in the block, region start, region end) and
        <out>.fa: each block with 50 kb of flank either side (less at a scaffold end), named after the block
report  per block, the read count of its 21-mers: at the homozygous peak = on both chromosome copies; at about half of
        it = on one copy only; above 1.5 x = a repeat the old assembly collapsed. Per block and assembly, how much of
        the block aligns (any alignment, and primary at MAPQ 60), where, and where each flank lands.
        <out>.tsv (one row per block and assembly) and <out>.alignments.tsv (every alignment >= 2 kb, old coordinates)
Usage: python3 missing_blocks.py bed --gff old.gff --unmapped unmapped_features.txt --asm old.fa --out missing_blocks
       python3 missing_blocks.py report --out missing_blocks --kmers counts.txt --hist reads.hist --paf new=a.paf hap2=b.paf ..
"""
import argparse, collections, re, statistics
ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["bed", "report"]); ap.add_argument("--paf", nargs="+", default=[])
for o in ("--gff", "--unmapped", "--asm", "--kmers", "--hist", "--out"): ap.add_argument(o)
a = ap.parse_args()
K, MIN_GENES, GAP, FLANK, MIN_ALN = 21, 5, 100000, 50000, 2000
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

if a.mode == "bed":
    un = {l.strip() for l in open(a.unmapped) if l.strip()}
    genes = collections.defaultdict(list)                   # old scaffold -> (start, end, unmapped)
    for line in open(a.gff):
        f = line.split("\t")
        if len(f) > 8 and f[2] == "gene":
            m = re.search(r"ID=([^;\n]+)", f[8])
            genes[f[0]].append((int(f[3]) - 1, int(f[4]), bool(m) and m.group(1) in un))
    seqs = fasta(a.asm)
    with open(f"{a.out}.bed", "w") as bed, open(f"{a.out}.fa", "w") as fa:
        for c, gs in genes.items():
            cl = []
            for s, e, _ in sorted(g for g in gs if g[2]):
                if cl and s - cl[-1][1] < GAP: cl[-1][1] = max(cl[-1][1], e); cl[-1][2] += 1
                else: cl.append([s, e, 1])
            for s, e, n in cl:
                if n < MIN_GENES: continue
                name = "old" + re.sub(r".*?(\d+)$", r"\1", c) + f":{s / 1e6:.2f}-{e / 1e6:.2f}Mb"
                fs, fe = max(0, s - FLANK), min(len(seqs[c]), e + FLANK)
                allg = sum(1 for g in gs if g[0] < e and g[1] > s)
                bed.write(f"{c}\t{s}\t{e}\t{name}\t{n}\t{allg}\t{fs}\t{fe}\n")
                fa.write(f">{name}\n{seqs[c][fs:fe]}\n")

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

    seqs = fasta(f"{a.out}.fa")
    blocks = []
    for line in open(f"{a.out}.bed"):
        c, s, e, name, n, allg, fs, fe = line.rstrip("\n").split("\t")
        blocks.append(dict(c=c, s=int(s), e=int(e), name=name, n=n, allg=allg, fs=int(fs), fe=int(fe)))
    pafs = {}
    for p in a.paf:
        asm, fn = p.split("=", 1); pafs[asm] = collections.defaultdict(list)
        for line in open(fn):
            f = line.rstrip("\n").split("\t")
            pafs[asm][f[0]].append(dict(qs=int(f[2]), qe=int(f[3]), st=f[4], t=f[5], ts=int(f[7]), te=int(f[8]),
                                        id=100 * int(f[9]) / max(1, int(f[10])), mq=int(f[11]), prim="tp:A:P" in f[12:]))

    def covered(al, s, e):
        iv = sorted((max(x["qs"], s), min(x["qe"], e)) for x in al if x["qe"] > s and x["qs"] < e)
        tot, cur = 0, None
        for x, y in iv:
            if cur and x <= cur[1]: cur[1] = max(cur[1], y)
            else: tot += cur[1] - cur[0] if cur else 0; cur = [x, y]
        return tot + (cur[1] - cur[0] if cur else 0)
    where = lambda x: f"{x['t']}:{x['ts'] + 1}-{x['te']}({x['st']},{x['mq']},{x['id']:.1f}%)"

    with open(f"{a.out}.tsv", "w") as out, open(f"{a.out}.alignments.tsv", "w") as aln:
        out.write("block\told_location\tunmapped_genes\tV2_genes\tlength_kb\tmedian_read_count\tkmers_not_in_reads_%\t"
                  f"one_copy_%(<{lo:.0f}x)\ttwo_copies_%({lo:.0f}-{hi:.0f}x)\trepeat_%(>{hi:.0f}x)\tassembly\t"
                  "block_aligned_%\tblock_aligned_primary_mapq60_%\tblock_targets\tleft_flank\tright_flank\n")
        aln.write("block\tassembly\told_start\told_end\tpart\ttarget\ttarget_start\ttarget_end\tstrand\tmapq\tidentity_%\tprimary\n")
        for b in blocks:
            bs, be = b["s"] - b["fs"], b["e"] - b["fs"]           # the block within its region
            core = seqs[b["name"]][bs:be].upper()
            r, L = rc(core), len(core)
            c = [cnt.get(min(core[j:j + K], r[L - j - K:L - j]), 0) for j in range(L - K + 1) if "N" not in core[j:j + K]]
            pct = lambda n: f"{100 * n / len(c):.1f}" if c else "NA"
            kstats = [f"{statistics.median(c) if c else 0:g}", pct(c.count(0)), pct(sum(1 for x in c if 0 < x < lo)),
                      pct(sum(1 for x in c if lo <= x <= hi)), pct(sum(1 for x in c if x > hi))]
            loc = f"{b['c']}:{b['s'] + 1}-{b['e']}"
            for asm, al in pafs.items():
                al = [x for x in al[b["name"]] if x["qe"] - x["qs"] >= MIN_ALN]
                good = [x for x in al if x["prim"] and x["mq"] >= 60]
                tb = collections.Counter()
                for x in al:
                    if x["qe"] > bs and x["qs"] < be: tb[x["t"]] += min(x["qe"], be) - max(x["qs"], bs)
                targets = ", ".join(f"{t} {v / 1e3:.0f} kb" for t, v in tb.most_common(3)) or "-"
                def flank(s, e):
                    x = max((x for x in al if x["prim"] and x["qe"] > s and x["qs"] < e),
                            key=lambda x: min(x["qe"], e) - max(x["qs"], s), default=None)
                    return where(x) if x else "-" if e > s else "no flank"
                out.write("\t".join([b["name"], loc, b["n"], b["allg"], f"{(be - bs) / 1e3:.0f}", *kstats, asm,
                                     f"{100 * covered(al, bs, be) / (be - bs):.0f}", f"{100 * covered(good, bs, be) / (be - bs):.0f}",
                                     targets, flank(0, bs), flank(be, b["fe"] - b["fs"])]) + "\n")
                for x in sorted(al, key=lambda x: x["qs"]):
                    mid = (x["qs"] + x["qe"]) / 2
                    part = "left flank" if mid < bs else "right flank" if mid >= be else "block"
                    aln.write("\t".join(map(str, [b["name"], asm, b["fs"] + x["qs"] + 1, b["fs"] + x["qe"], part, x["t"],
                                                  x["ts"] + 1, x["te"], x["st"], x["mq"], f"{x['id']:.1f}", x["prim"]])) + "\n")
    print(f"homozygous peak {hom}x; {len(blocks)} blocks of >= {MIN_GENES} unmapped genes: {a.out}.tsv, {a.out}.alignments.tsv")
