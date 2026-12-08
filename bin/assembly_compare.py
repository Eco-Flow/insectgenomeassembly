#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Old vs new assembly side by side: size, scaffold and contig N50/L50/N90, gaps, chromosomes (count, sizes, share of the
assembly), telomere caps and complete (T2T) chromosomes, internal telomere arrays, and where the 296-bp satellite sits.
Each assembly is one argument, name=...,layout=...[,key=value...]:
  layout     an AGP (tracks in contig coordinates are lifted onto it; contigs = its W lines) or a lengths file (.fai,
             .genome, chrom.sizes; tracks already in its coordinates; contigs = the sequence split at --gaps)
  telomeres  BED from contig_telomeres.py (strand - = C-rich, + = G-rich)
  satellite  BED of 296-bp satellite arrays (trf_satellite_bed.py)
  gaps       BED of N runs (lengths-file layouts only; an AGP has its own gaps)
  roles      curated.layout.tsv from auto_curate.py (chrom / unloc / unplaced by layout name)
  busco      BUSCO full_table.tsv (contig or sequence names): where the complete BUSCO genes sit (chromosomes or not)
Without roles, names decide (chr01 = chromosome, chr01_unloc_1 = unlocalized, the rest unplaced); with no chrNN names,
every sequence of at least --min-chrom is a chromosome (the old assembly: HiC_scaffold_1-39).
Capped end and T2T: an array of >= 2 kb (--min-telomere) within 10 kb of the end pointing outwards, the rule step 6e's
layout uses (auto_curate.py, 11 Nov 2026); one more row counts arrays of any length, as contig_telomeres.py (step 3) does.
Internal = >= 2 kb, > 10 kb from an end, on sequences >= 100 kb; "at a gap" = within 1.5 kb of a gap or contig join.
Optional: --old-paf contigs_vs_old.paf (minimap2, new contigs vs the old assembly) traces each old chromosome into the
first AGP assembly: how many Mb went to which new chromosome, to unlocalized or unplaced pieces, or are not in the new
contigs by a unique alignment (MAPQ >= 10; mostly satellite, from the old assembly's satellite BED). Each old bp is
counted once: new chromosome first, then unlocalized, then unplaced.
Usage: python3 assembly_compare.py name=old,layout=old.fa.fai,telomeres=old.telomeres.bed,satellite=old.satellite.bed,gaps=old.gaps.bed \
         name=new,layout=curated.agp,telomeres=contigs.telomeres.bed,satellite=contigs.satellite.bed,roles=curated.layout.tsv \
         [--old-paf contigs_vs_old.paf] [--min-telomere 2000] [--out compare]
Output: <out>.summary.tsv (measure x assembly), <out>.chromosomes.tsv (one row per chromosome), <out>.old_to_new.tsv
"""
import argparse, collections, re, statistics
ap = argparse.ArgumentParser(); ap.add_argument("assembly", nargs="+")
ap.add_argument("--min-chrom", type=int, default=1000000); ap.add_argument("--old-paf"); ap.add_argument("--out", default="compare")
ap.add_argument("--min-telomere", type=int, default=2000, help="shortest array that caps a chromosome end (as in auto_curate.py)")
ap.add_argument("--sat-label", default="296-bp satellite", help="name of the satellite in the table (P. dominula: 169-bp satellite)")
a = ap.parse_args()
END, MIN_INT, MIN_SEQ, NEAR_GAP = 10000, 2000, 100000, 1500

def bed(fn):
    for l in open(fn):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 3 and not l.startswith(("#", "track")): yield f
def merged(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out
def nx(lengths, x):
    """(Nx, Lx) of a list of lengths"""
    tot, run = sum(lengths), 0
    for i, l in enumerate(sorted(lengths, reverse=True)):
        run += l
        if run >= tot * x / 100: return l, i + 1
    return 0, 0

class Assembly:
    def __init__(self, spec):
        o = dict(kv.split("=", 1) for kv in spec.split(","))
        self.name = o["name"]; self.length, self.parts, self.gaps, self.contigs = {}, collections.defaultdict(list), collections.defaultdict(list), []
        if o["layout"].endswith(".agp"):
            for l in open(o["layout"]):
                if l.startswith("#"): continue
                f = l.rstrip("\n").split("\t")
                ob, oe = int(f[1]), int(f[2]); self.length[f[0]] = max(self.length.get(f[0], 0), oe)
                if f[4] in ("N", "U"): self.gaps[f[0]].append((ob - 1, oe))
                else:
                    self.parts[f[5]].append((f[0], ob - 1, oe, int(f[6]) - 1, int(f[7]), f[8])); self.contigs.append(oe - ob + 1)
        else:
            for l in open(o["layout"]):
                f = l.split()
                if len(f) >= 2: self.length[f[0]] = int(f[1])
            for f in bed(o["gaps"]) if o.get("gaps") else ():
                self.gaps[f[0]].append((int(f[1]), int(f[2])))
            for n, L in self.length.items():                       # contigs = sequence between gaps
                p = 0
                for s, e in sorted(self.gaps[n]): self.contigs.append(s - p); p = e
                self.contigs.append(L - p)
            self.contigs = [c for c in self.contigs if c > 0]
        self.role = {}
        if o.get("roles"):
            for l in open(o["roles"]):
                f = l.rstrip("\n").split("\t")
                if f[0] != "line": self.role[f[1]] = f[2]
        for n, L in self.length.items():
            if n in self.role: continue
            if any(re.fullmatch(r"chr\d+", m) for m in self.length):
                self.role[n] = "chrom" if re.fullmatch(r"chr\d+", n) else "unloc" if "_unloc" in n else "unplaced"
            else: self.role[n] = "chrom" if L >= a.min_chrom else "unplaced"
        self.tel, self.sat = collections.defaultdict(list), collections.defaultdict(list)
        for f in bed(o["telomeres"]) if o.get("telomeres") else ():
            for n, s, e, st in self.lift(f[0], int(f[1]), int(f[2]), f[5] if len(f) > 5 else "."): self.tel[n].append((s, e, st))
        for f in bed(o["satellite"]) if o.get("satellite") else ():
            for n, s, e, _ in self.lift(f[0], int(f[1]), int(f[2]), "."): self.sat[n].append((s, e))
        self.sat = {n: merged(v) for n, v in self.sat.items()}
        self.busco = collections.Counter()                          # role of the sequence holding each complete BUSCO gene
        for l in open(o["busco"]) if o.get("busco") else ():
            f = l.rstrip("\n").split("\t")
            if l.startswith("#") or len(f) < 5 or f[1] not in ("Complete", "Duplicated"): continue
            hit = self.lift(f[2], int(f[3]), int(f[4]), ".")
            self.busco[(f[1], self.role[hit[0][0]] if hit else "missing")] += 1
        self.has_busco = bool(o.get("busco"))

    def pieces(self, c, s, e):
        """contig interval -> [(sequence, x0, x1, (ob, cb, ce, ori))]: the part of [s, e) in each layout piece"""
        if c in self.length: return [(c, s, e, None)]                 # already in sequence coordinates
        out = []
        for n, ob, oe, cb, ce, ori in self.parts.get(c, ()):
            x0, x1 = max(s, cb), min(e, ce)
            if x0 < x1: out.append((n, x0, x1, (ob, cb, ce, ori)))
        return out
    def lift(self, c, s, e, st):
        """contig interval -> [(sequence, start, end, strand)]"""
        out = []
        for n, x0, x1, p in self.pieces(c, s, e):
            if p is None: out.append((n, x0, x1, st)); continue
            ob, cb, ce, ori = p
            if ori == "-": out.append((n, ob + (ce - x1), ob + (ce - x0), {"+": "-", "-": "+"}.get(st, st)))
            else: out.append((n, ob + (x0 - cb), ob + (x1 - cb), st))
        return out

    def chrom(self, n):
        L = self.length[n]; t = self.tel.get(n, [])
        capped = lambda side, m: (any(s < END and st == "-" and e - s >= m for s, e, st in t) if side == "L"
                                  else any(e > L - END and st == "+" and e - s >= m for s, e, st in t))
        left, right = capped("L", a.min_telomere), capped("R", a.min_telomere)
        left_any, right_any = capped("L", 1), capped("R", 1)   # any array, as contig_telomeres.py counts
        internal = [(s, e) for s, e, st in t if e - s >= MIN_INT and s >= END and e <= L - END]
        at_gap = sum(any(g0 - NEAR_GAP <= e and s <= g1 + NEAR_GAP for g0, g1 in self.gaps.get(n, ())) for s, e in internal)
        sat = self.sat.get(n, []); sat_bp = sum(e - s for s, e in sat)
        tenth = L / 10
        sat_end = sum(max(0, min(e, tenth) - s) + max(0, e - max(s, L - tenth)) for s, e in sat)
        big = [(s, e) for s, e in sat if e - s >= 50000]
        big_internal = sum(1 for s, e in big if s > 200000 and e < L - 200000)
        return dict(left=left, right=right, left_any=left_any, right_any=right_any, internal=len(internal), at_gap=at_gap, sat=sat_bp, sat_end=sat_end,
                    big=len(big), big_internal=big_internal)

    def summary(self):
        L = self.length; byrole = collections.defaultdict(list)
        for n in L: byrole[self.role[n]].append(n)
        ch = sorted(byrole["chrom"], key=lambda n: -L[n]); cs = [L[n] for n in ch]; tot = sum(L.values())
        info = {n: self.chrom(n) for n in ch}
        allint = sum(self.chrom(n)["internal"] for n in L if L[n] >= MIN_SEQ)
        allgap = sum(self.chrom(n)["at_gap"] for n in L if L[n] >= MIN_SEQ)
        sat_role = {r: sum(sum(e - s for s, e in self.sat.get(n, [])) for n in ns) for r, ns in byrole.items()}
        sat_tot = sum(sat_role.values())
        caps = sum(i["left"] + i["right"] for i in info.values()); t2t = sum(i["left"] and i["right"] for i in info.values())
        caps_any = sum(i["left_any"] + i["right_any"] for i in info.values())
        t2t_any = sum(i["left_any"] and i["right_any"] for i in info.values())
        s50, l50 = nx(list(L.values()), 50); s90, l90 = nx(list(L.values()), 90)
        c50, cl50 = nx(self.contigs, 50); c90, _ = nx(self.contigs, 90)
        ngaps = sum(len(v) for v in self.gaps.values()); gap_bp = sum(e - s for v in self.gaps.values() for s, e in v)
        un, ul = byrole.get("unloc", []), byrole.get("unplaced", [])
        mb = lambda x: f"{x/1e6:.1f}"
        rows = [
            ("Total length (Mb)", mb(tot)), ("Sequences", len(L)),
            ("Scaffold N50 (Mb) / L50", f"{s50/1e6:.2f} / {l50}"), ("Scaffold N90 (Mb) / L90", f"{s90/1e6:.2f} / {l90}"),
            ("Contigs", len(self.contigs)), ("Contig N50 (Mb) / L50", f"{c50/1e6:.2f} / {cl50}"), ("Contig N90 (Mb)", f"{c90/1e6:.2f}"),
            ("Gaps (joins) in the assembly", f"{ngaps} ({gap_bp/1e3:.0f} kb of N)"),
            ("Chromosomes", len(ch)),
            ("In chromosomes (Mb, % of assembly)", f"{mb(sum(cs))} ({100*sum(cs)/tot:.1f}%)"),
            ("Unlocalized pieces (n, Mb)", f"{len(un)}, {mb(sum(L[n] for n in un))}"),
            ("Unplaced (n, Mb)", f"{len(ul)}, {mb(sum(L[n] for n in ul))}"),
            ("Chromosome size: largest / median / smallest (Mb)", f"{cs[0]/1e6:.1f} / {statistics.median(cs)/1e6:.1f} / {cs[-1]/1e6:.1f}"),
            (f"Chromosome ends with a telomere (array >= {a.min_telomere/1000:g} kb)", f"{caps}/{2*len(ch)} ({100*caps/(2*len(ch)):.0f}%)"),
            ("Complete chromosomes (telomere at both ends)", t2t),
            ("Chromosomes with no telomere", sum(not i["left"] and not i["right"] for i in info.values())),
            ("  counting arrays of any length: ends with a telomere / complete chromosomes", f"{caps_any}/{2*len(ch)} / {t2t_any}"),
            ("Internal telomere arrays >= 2 kb", f"{allint} ({allgap} at gaps or joins)"),
            (f"{a.sat_label} (Mb, % of assembly)", f"{mb(sat_tot)} ({100*sat_tot/tot:.1f}%)"),
            ("  in chromosomes / unlocalized / unplaced (Mb)",
             f"{mb(sat_role.get('chrom', 0))} / {mb(sat_role.get('unloc', 0))} / {mb(sat_role.get('unplaced', 0))}"),
            ("  satellite share of the chromosomes", f"{100*sat_role.get('chrom', 0)/max(1, sum(cs)):.1f}%"),
            ("  chromosome satellite in the terminal 10% at either end (20% expected)",
             f"{100*sum(i['sat_end'] for i in info.values())/max(1, sat_role.get('chrom', 0)):.0f}%"),
            ("  satellite blocks >= 50 kb in chromosomes: inside (> 200 kb from an end) / all",
             f"{sum(i['big_internal'] for i in info.values())} / {sum(i['big'] for i in info.values())}"),
        ]
        if self.has_busco:
            b = self.busco; n = sum(b.values())
            rows.append(("Complete BUSCO genes (single, duplicated): on chromosomes / unlocalized / unplaced",
                         " / ".join(f"{b[('Complete', r)]}, {b[('Duplicated', r)]}" for r in ("chrom", "unloc", "unplaced")) +
                         (f" (not located: {b[('Complete', 'missing')] + b[('Duplicated', 'missing')]})" if b[('Complete', 'missing')] + b[('Duplicated', 'missing')] else "")))
        else: rows.append(("Complete BUSCO genes (single, duplicated): on chromosomes / unlocalized / unplaced", "NA"))
        chrows = [(self.name, n, L[n], int(i["left"]) + int(i["right"]), int(i["left_any"]) + int(i["right_any"]), i["internal"], i["sat"], i["sat_end"]) for n, i in info.items()]
        return rows, chrows

asm = [Assembly(s) for s in a.assembly]
res = [x.summary() for x in asm]
with open(f"{a.out}.summary.tsv", "w") as fh:
    fh.write("measure\t" + "\t".join(x.name for x in asm) + "\n")
    for i, (m, _) in enumerate(res[0][0]): fh.write(m + "\t" + "\t".join(str(r[0][i][1]) for r in res) + "\n")
with open(f"{a.out}.chromosomes.tsv", "w") as fh:
    fh.write("assembly\tchromosome\tlength\ttelomere_ends\ttelomere_ends_any_array\tinternal_telomere_arrays\tsatellite_bp\tsatellite_bp_terminal_10pct\n")
    for r in res:
        for row in r[1]: fh.write("\t".join(map(str, row)) + "\n")
print(open(f"{a.out}.summary.tsv").read(), end="")

if a.old_paf:
    old, new = asm[0], next(x for x in asm if x.parts)        # trace old chromosomes into the first AGP assembly
    iv = collections.defaultdict(lambda: collections.defaultdict(list))   # old chromosome -> new sequence -> old intervals
    for line in open(a.old_paf):
        f = line.rstrip("\n").split("\t")
        if len(f) < 12 or "tp:A:P" not in f[12:] or int(f[11]) < 10 or int(f[3]) - int(f[2]) < 10000: continue
        q, qs, qe, st, t, ts, te = f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8])
        if t not in old.length or old.role[t] != "chrom": continue
        k = (te - ts) / (qe - qs)
        for n, x0, x1, _ in new.pieces(q, qs, qe):               # the old span of the query part in each new piece
            b, e = (ts + (x0 - qs) * k, ts + (x1 - qs) * k) if st == "+" else (te - (x1 - qs) * k, te - (x0 - qs) * k)
            iv[t][n].append((int(b), int(e)))
    size = lambda v: sum(e - s for s, e in merged(v))
    with open(f"{a.out}.old_to_new.tsv", "w") as fh:
        fh.write("old\tlength_Mb\tnew_chromosomes_Mb\tunloc_Mb\tunplaced_Mb\tnot_matched_Mb\tof_which_satellite_Mb\n")
        for t in sorted((n for n in old.length if old.role[n] == "chrom"), key=lambda n: -old.length[n]):
            by = iv[t]; grp = lambda r: [x for n, v in by.items() if new.role[n] == r for x in v]
            ch_iv, un_iv, up_iv = grp("chrom"), grp("unloc"), grp("unplaced")
            cov = merged(ch_iv + un_iv + up_iv); unal = old.length[t] - sum(e - s for s, e in cov)
            unloc = size(ch_iv + un_iv) - size(ch_iv); unpl = size(ch_iv + un_iv + up_iv) - size(ch_iv + un_iv)
            sat = old.sat.get(t, []); sat_cov = 0
            for s, e in sat:                                      # satellite bp outside the aligned blocks
                sat_cov += (e - s) - sum(max(0, min(e, ce) - max(s, cs)) for cs, ce in cov)
            chs = sorted(((n, size(v)) for n, v in by.items() if new.role[n] == "chrom"), key=lambda x: -x[1])
            chs = [(n, v) for n, v in chs if v >= 100000]
            lab = re.sub(r"HiC_scaffold_(\d+)", r"old\1", t)
            fh.write(f"{lab}\t{old.length[t]/1e6:.2f}\t" + " ".join(f"{n}:{v/1e6:.2f}" for n, v in chs) +
                     f"\t{unloc/1e6:.2f}\t{unpl/1e6:.2f}\t{unal/1e6:.2f}\t{sat_cov/1e6:.2f}\n")
    print(f"\nold chromosomes traced into {new.name}: {a.out}.old_to_new.tsv")
