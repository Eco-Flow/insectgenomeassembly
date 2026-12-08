#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Build the curated chromosome layout from the step 6b/6d evidence, by rule rather than by hand.
Rules (README, "Manual curation"):
  cuts       6b's cuts.tsv: the verified YaHS breaks (junctions_yahs.cuts.tsv: contact across at background within 1 Mb
             and at 1-3 Mb) and the telomere tails (telomere_tails.py: a telomere array >= 2 kb facing a contig end,
             within 100 kb of it, marks the chromosome end; the sequence beyond it is cut off)
  caps       a piece end is capped when a telomere array >= 2 kb (--min-telomere) facing out lies within 10 kb of it;
             this includes piece ends made by a cut. The 2-kb minimum (11 Nov 2026) is the telomere-tail rule's: capped
             contig ends carry >= 2.8 kb (L. flavolineata) or >= 3.4 kb (P. dominula), except four ends with 0.5-0.8 kb
             arrays (one in L. flavolineata, three in P. dominula), one of which had given L. flavolineata G12 three
             capped chains. Steps 3 and 7 count any array within 10 kb (contig_telomeres.py); the layout does not rest
             on the shorter ones
  joins      contig ends joined only where junctions.tsv says 'linked' (YaHS joins and mutual-best end links); YaHS joins
             too short to test are kept (YaHS's own evidence, not contradicted); then, once all of those are made, joins
             that are 'far only' (contact below the linked threshold within 1 Mb but above it at 1-3 Mb: an unassembled
             or unmappable stretch, such as centromeric satellite, at the junction; 10 Nov 2026). Never at a
             telomere-capped end; never between two Hi-C groups (an unassigned contig joined to a group member is taken
             into that group)
  chain ends (--chain-joins; 11 Nov 2026) joins between the free (uncapped) ends of chains of one group, from
             chain_links.py: each end the other's best Hi-C partner among the group's free chain ends, and the junction
             test passed at the chain level (linked or far only). Made after all the joins above, with the same checks
             (never at a capped end, never between groups, no end joined twice, no loop). Step 6e runs this script
             twice: the first pass (without them) gives the chains that chain_links.py orders. Why: with short contigs a
             group holds many chains, which were otherwise left unlocalized (L. flavolineata, first run: 204.8 Mb).
             chain_links.py takes every chain of the first pass as a unit, including each arm of a two-arm chromosome,
             so the second pass can fill the space between two arms; arms still apart after it are joined as below
  chromosome one Hi-C group = one chromosome, built from the joined chains:
               a chain capped at both ends is a chromosome by itself (one group can then hold two chromosomes);
               two chains capped at one end each are the two arms of one chromosome: telomere ... A | B ... telomere,
               joined at the uncapped ends (step 6d) - the telomeres fix the order and orientation;
               one capped chain is a chromosome with one telomere, its cap placed first;
               three or more capped chains are not joined (flagged for review);
             capped chains shorter than --min-anchor (one cap) or --min-chrom (two caps) do not define chromosome ends
  arm        (--end-links) an ungrouped chain capped at one end joins a group whose only one-capped chain it pairs with: the
             free ends of the two are each other's best end link (6b). The telomeres then fix order and orientation, as
             for any two arms. For contigs with too few unique Hi-C pairs to be grouped or to pass the junction test
  unloc    the group's other chains go in as unlocalized pieces of its chromosome (position or orientation unknown); if
             the group holds no chromosome or several incomplete ones they become unplaced
  unplaced   everything else, in the YaHS joins that pass the test above
Usage: python3 auto_curate.py grouping.groups.bed junctions.tsv cuts.tsv contigs.genome contigs.telomeres.bed
       out_JBAT.assembly [--liftover out_JBAT.liftover.agp] [--satellite contigs.satellite.bed]
       [--end-links grouping.end_links.tsv] [--chain-joins chain_links.joins.tsv] [--min-anchor 300000]
       [--min-chrom 1000000] [--min-telomere 2000] [--gap 100] [--prefix curated]
Output: <prefix>.assembly (JBAT: import onto out_JBAT.hic to check; save as 05_yahs/out_JBAT.review.assembly for step 7),
        <prefix>.agp (contig coordinates, for a preview), <prefix>.layout.tsv (one row per .assembly line, for naming in
        step 7), <prefix>.log.tsv (every decision, for the Methods)
"""
import argparse, collections
ap = argparse.ArgumentParser()
for x in ("groups", "junctions", "cuts", "lengths", "telomeres", "assembly"): ap.add_argument(x)
ap.add_argument("--liftover"); ap.add_argument("--satellite"); ap.add_argument("--end-links"); ap.add_argument("--chain-joins")
ap.add_argument("--min-anchor", type=int, default=300000); ap.add_argument("--min-telomere", type=int, default=2000)
ap.add_argument("--min-chrom", type=int, default=1000000); ap.add_argument("--gap", type=int, default=100)
ap.add_argument("--prefix", default="curated")
ap.add_argument("--unloc-into", help="lines 'piece target_piece' (layout first_component form, contig:start-end): the chain "
                "holding the first piece becomes an unlocalized piece of the chromosome holding the second (arm_pairs.py, "
                "17 Nov 2026: a line capped at both ends whose whole-line Hi-C contact puts it in another chromosome)")
a = ap.parse_args()
clen = {l.split()[0]: int(l.split()[1]) for l in open(a.lengths) if l.strip()}
log = []
def note(*f): log.append("\t".join(str(x) for x in f))

# pieces: contigs cut at the verified breaks and telomere tails; a piece is (contig, start, end), 0-based half-open
why_cut = {"yahs_break": "verified YaHS break (junctions_yahs.cuts.tsv)",
           "telomere_tail": "telomere array facing the contig end; the sequence beyond it is cut off (telomere_tails.py)"}
cuts = collections.defaultdict(set)
for l in open(a.cuts):
    f = l.split()
    if len(f) > 1 and f[0] in clen and 0 < int(f[1]) < clen[f[0]] and int(f[1]) not in cuts[f[0]]:
        cuts[f[0]].add(int(f[1])); note("cut", f[0], f[1], "", why_cut.get(f[2] if len(f) > 2 else "", "cut"))
bounds = {c: [0] + sorted(cuts[c]) + [L] for c, L in clen.items()}
pieces = [(c, s, e) for c in clen for s, e in zip(bounds[c], bounds[c][1:])]
end_piece = lambda c, side: (c, *bounds[c][:2]) if side == "L" else (c, *bounds[c][-2:])
plen = lambda p: p[2] - p[1]
pid = lambda p: p[0] if len(bounds[p[0]]) == 2 else f"{p[0]}:{p[1]+1}-{p[2]}"
tel = collections.defaultdict(list)   # contig -> [(start, end, strand)] of the telomere arrays >= --min-telomere (step 6 track)
for l in open(a.telomeres):
    f = l.rstrip("\n").split("\t")
    if len(f) >= 6 and int(f[2]) - int(f[1]) >= a.min_telomere: tel[f[0]].append((int(f[1]), int(f[2]), f[5]))
def cap(p, side, w=10000):  # is this end of the piece capped: an array >= 2 kb facing out within 10 kb of it (C-rich at L, G-rich at R)?
    c, s, e = p
    if side == "L": return any(st == "-" and b < s + w and en > s for b, en, st in tel[c])
    return any(st == "+" and en > e - w and b < e for b, en, st in tel[c])
sat = collections.defaultdict(list)
if a.satellite:
    for l in open(a.satellite):
        f = l.split(); sat[f[0]].append((int(f[1]), int(f[2])))
def sat_end(p, side, w=200000, need=50000):
    lo, hi = (p[1], p[1] + w) if side == "L" else (p[2] - w, p[2])
    return sum(max(0, min(e, hi) - max(s, lo)) for s, e in sat[p[0]]) >= need
group = {}
for l in open(a.groups):
    f = l.split()
    for p in pieces:
        if p[0] == f[0] and min(p[2], int(f[2])) - max(p[1], int(f[1])) > plen(p) / 2: group[p] = f[3].rstrip("*")

# joins
cand = {}
for l in open(a.junctions):
    f = l.rstrip("\n").split("\t")
    if f[0] != "join" or f[1] not in ("yahs_join", "mutual_best"): continue
    ea, eb = (f[2], f[3]), (f[4], f[5])
    k = frozenset((ea, eb))
    r = cand.setdefault(k, {"ends": (ea, eb), "src": set(), "verdict": f[14], "ratio": f[6], "far": f[7]})
    r["src"].add(f[1])
used, adj, parent = {}, collections.defaultdict(dict), {p: p for p in pieces}
def root(p):
    while parent[p] != p: parent[p] = parent[parent[p]]; p = parent[p]
    return p
def key(r):  # linked (and YaHS joins too short to test) first, then 'far only'; within each, by sources and ratio
    try: x = float(r["ratio"])
    except ValueError: x = 0.0
    return (r["verdict"] != "far only", len(r["src"]), x)
for r in sorted(cand.values(), key=key, reverse=True):
    (ca, sa), (cb, sb) = r["ends"]; src = "+".join(sorted(r["src"])); v = r["verdict"]
    what = f"{ca}:{sa}-{cb}:{sb}"
    if not (v in ("linked", "far only") or (v == "too short to test" and "yahs_join" in r["src"])):
        note("no join", what, src, v, "far excess: the far parts are closer than this join would put them (junction_test.py)"
             if v == "far excess" else "not linked"); continue
    pa, pb = end_piece(ca, sa), end_piece(cb, sb)
    if cap(pa, sa) or cap(pb, sb):
        note("no join", what, src, v, "telomere-capped end (rule 1)" + ("; both capped: 6d puts the two contigs on one "
             "chromosome, joined at their other ends if both are one-capped chains" if cap(pa, sa) and cap(pb, sb) else ""))
        continue
    ga, gb = group.get(pa), group.get(pb)
    if ga and gb and ga != gb: note("no join", what, src, v, f"different Hi-C groups {ga}/{gb} (rule 5)"); continue
    if (pa, sa) in used or (pb, sb) in used: note("no join", what, src, v, "end already joined to a better-supported partner"); continue
    if root(pa) == root(pb): note("no join", what, src, v, "would close a loop"); continue
    used[(pa, sa)] = used[(pb, sb)] = True; adj[pa][sa] = (pb, sb); adj[pb][sb] = (pa, sa); parent[root(pa)] = root(pb)
    note("join", what, src, v, f"ratio {r['ratio']}" + (f" within 1 Mb, {r['far']} at 1-3 Mb: an unassembled stretch at "
         "the junction (made after the linked joins)" if v == "far only" else ""))
# chain rule: joins between free chain ends of one group (chain_links.py), after all the joins above
if a.chain_joins:
    byid = {pid(p): p for p in pieces}
    for l in open(a.chain_joins):
        f = l.rstrip("\n").split("\t")
        if not f or f[0] == "piece_a": continue
        if f[0] not in byid or f[2] not in byid: raise SystemExit(f"--chain-joins: unknown piece in {f[:4]} (layout changed since?)")
        pa, sa, pb, sb, v = byid[f[0]], f[1], byid[f[2]], f[3], f[4]
        what = f"{pid(pa)}:{sa}-{pid(pb)}:{sb}"
        why = f"chain ends {f[8]} and {f[9]}: each other's best partner (score {f[7]}), ratio {f[5]} within 1 Mb, {f[6]} at 1-3 Mb"
        if cap(pa, sa) or cap(pb, sb): note("no join", what, "chain_rule", v, "telomere-capped end (rule 1)"); continue
        ga, gb = group.get(pa), group.get(pb)
        if ga and gb and ga != gb: note("no join", what, "chain_rule", v, f"different Hi-C groups {ga}/{gb} (rule 5)"); continue
        if (pa, sa) in used or (pb, sb) in used: note("no join", what, "chain_rule", v, "end already joined"); continue
        if root(pa) == root(pb): note("no join", what, "chain_rule", v, "would close a loop"); continue
        used[(pa, sa)] = used[(pb, sb)] = True; adj[pa][sa] = (pb, sb); adj[pb][sb] = (pa, sa); parent[root(pa)] = root(pb)
        note("join", what, "chain_rule", v, why)

# chains: [(piece, orientation)] read left to right
def walk(p, enter):
    out = []
    while True:
        o = "+" if enter == "L" else "-"; out.append((p, o))
        leave = "R" if o == "+" else "L"
        if leave not in adj[p]: return out
        p, enter = adj[p][leave]
chains, seen = [], set()
for p in pieces:
    if p in seen: continue
    if "L" not in adj[p]: ch = walk(p, "L")
    elif "R" not in adj[p]: ch = walk(p, "R")
    else: continue
    seen.update(x for x, _ in ch); chains.append(ch)
flip = lambda ch: [(p, "-" if o == "+" else "+") for p, o in reversed(ch)]
lcap = lambda ch: cap(ch[0][0], "L" if ch[0][1] == "+" else "R")
rcap = lambda ch: cap(ch[-1][0], "R" if ch[-1][1] == "+" else "L")
clength = lambda ch: sum(plen(p) for p, _ in ch)
cname = lambda ch: " ".join(pid(p) + o for p, o in ch)
# --unloc-into: chains to place as unlocalized pieces of another chromosome (by any of their pieces)
pkey = lambda p: f"{p[0]}:{p[1]+1}-{p[2]}"
moved = {}   # id(chain) -> set of the target chain's pieces
if a.unloc_into:
    chain_of = {pkey(p): ch for ch in chains for p, _ in ch}
    for l in open(a.unloc_into):
        f = l.split()
        if len(f) < 2 or l.startswith("#"): continue
        if f[0] in chain_of and f[1] in chain_of: moved[id(chain_of[f[0]])] = {p for p, _ in chain_of[f[1]]}
        else: log.append(f"FLAG\t{f[0]}\t{f[1]}\t\t--unloc-into: piece not in this layout")
# a chain takes its group from its grouped pieces (unassigned pieces joined to a group member are pulled in)
cg = {}
for i, ch in enumerate(chains):
    gs = {group[p] for p, _ in ch if p in group}
    cg[i] = gs.pop() if len(gs) == 1 else None
    for p, _ in ch:
        if p not in group and cg[i]: note("into group", pid(p), cg[i], "", "joined (linked) to a member of the group")
# an ungrouped one-capped chain pairs with a group's only one-capped chain when their free ends are each other's best link
lfree = lambda ch: (ch[0][0], "L" if ch[0][1] == "+" else "R")
rfree = lambda ch: (ch[-1][0], "R" if ch[-1][1] == "+" else "L")
if a.end_links:
    byname, best = {pid(p): p for p in pieces}, {}
    for l in open(a.end_links):
        f = l.rstrip("\n").split("\t")
        if f[0] == "end" or f[3] == "-": continue
        (e, es), (b, bs) = (x.replace("(T)", "").rsplit(":", 1) for x in (f[0], f[3]))
        if e in byname and b in byname: best[(byname[e], es)] = ((byname[b], bs), f[10] == "yes")
    tip = {end: i for i, ch in enumerate(chains) for end in (lfree(ch), rfree(ch))}
    anchors = collections.Counter(cg[i] for i, ch in enumerate(chains)
                                  if cg[i] and lcap(ch) != rcap(ch) and clength(ch) >= a.min_anchor)
    for i, ch in enumerate(chains):
        if cg[i] or lcap(ch) == rcap(ch) or clength(ch) < a.min_anchor: continue
        free = rfree(ch) if lcap(ch) else lfree(ch)
        pe, mutual = best.get(free, (None, False))
        j = tip.get(pe)
        if not mutual or j is None or not cg[j] or anchors[cg[j]] != 1 or cap(*pe): continue
        cj = chains[j]
        if lcap(cj) == rcap(cj) or clength(cj) < a.min_anchor: continue
        cg[i] = cg[j]; anchors[cg[j]] += 1
        note("into group", cname(ch), cg[j], f"{clength(ch)/1e6:.2f} Mb", f"other arm of {cname(cj)}: free ends "
             f"{pid(free[0])}:{free[1]} and {pid(pe[0])}:{pe[1]} are each other's best end link (6b); too few unique Hi-C "
             "pairs for the grouping or the junction test")

# chromosomes
lines = []   # dicts: role, name, group, parts [(chain, gap_after)], note
bygroup = collections.defaultdict(list)
for i, ch in enumerate(chains):
    if cg[i]: bygroup[cg[i]].append(ch)
for g in sorted(bygroup, key=lambda g: -sum(clength(c) for c in bygroup[g])):
    chs = sorted(bygroup[g], key=clength, reverse=True)
    into = [c for c in chs if id(c) in moved]; chs = [c for c in chs if id(c) not in moved]
    t2t = [c for c in chs if lcap(c) and rcap(c) and clength(c) >= a.min_chrom]
    one = [c for c in chs if (lcap(c) != rcap(c)) and clength(c) >= a.min_anchor]
    rest = [c for c in chs if c not in t2t and c not in one]
    one = [c if lcap(c) else flip(c) for c in one]                     # cap first
    inner = lambda c: sat_end(c[-1][0], "R" if c[-1][1] == "+" else "L")   # uncapped end of a cap-first chain
    chroms, flags = [], []
    for c in t2t: chroms.append({"parts": [c], "how": "chain capped at both ends", "complete": True})
    if len(one) == 2:
        a1, a2 = one
        chroms.append({"parts": [a1, flip(a2)], "how": "two one-capped chains joined at their uncapped ends (6d)"
                       + ("; satellite at the junction" if inner(a1) or inner(a2) else ""), "complete": True})
    elif len(one) == 1: chroms.append({"parts": [one[0]], "how": "one capped chain", "complete": False})
    elif len(one) >= 3:
        flags.append(f"{len(one)} one-capped chains: not joined, review in Juicebox")
        for c in one: chroms.append({"parts": [c], "how": "one capped chain (group with several)", "complete": False})
    if not chroms:
        chroms.append({"parts": [chs[0]], "how": "no telomere cap in the group: longest chain", "complete": False})
        rest.remove(chs[0])
    chroms.sort(key=lambda ch: -sum(clength(c) for c in ch["parts"]))
    for k, ch in enumerate(chroms):
        ch["name"] = g if len(chroms) == 1 else f"{g}{'abcdefghij'[k]}"
    incomplete = [ch for ch in chroms if not ch["complete"]]
    target = incomplete[0] if len(incomplete) == 1 else (chroms[0] if len(chroms) == 1 else None)
    for ch in chroms:
        lines.append({"role": "chrom", "name": ch["name"], "group": g, "parts": ch["parts"], "note": ch["how"]})
        note("chromosome", ch["name"], g, f"{sum(clength(c) for c in ch['parts'])/1e6:.2f} Mb",
             ch["how"] + ": " + " | ".join(cname(c) for c in ch["parts"]))
        if ch is target:
            for k, c in enumerate(rest, 1):
                capn = lcap(c) + rcap(c)
                lines.append({"role": "unloc", "name": f"{ch['name']}_unloc{k}", "group": g, "parts": [c],
                              "note": "position or orientation unknown" + (f"; carries {capn} telomere cap(s)" if capn else "")})
                note("unloc", f"{ch['name']}_unloc{k}", g, f"{clength(c)/1e6:.2f} Mb", cname(c) + (f" ({capn} cap)" if capn else ""))
    for c in into:   # Hi-C puts the whole chain in another line of this group (arm_pairs.py): unlocalized there
        host = next((ch for ch in chroms if any(p in moved[id(c)] for part in ch["parts"] for p, _ in part)), None)
        if host is None:
            lines.append({"role": "unplaced", "name": "", "group": g, "parts": [c], "note": "--unloc-into target not a chromosome here"}); continue
        k = 1 + sum(1 for x in lines if x["role"] == "unloc" and x["name"].startswith(host["name"] + "_unloc"))
        capn = lcap(c) + rcap(c)
        lines.append({"role": "unloc", "name": f"{host['name']}_unloc{k}", "group": g, "parts": [c],
                      "note": f"whole-line Hi-C contact puts it in this chromosome (arm_pairs.py); position and orientation unknown; carries {capn} telomere cap(s)"})
        note("unloc", f"{host['name']}_unloc{k}", g, f"{clength(c)/1e6:.2f} Mb", cname(c) + f" ({capn} caps; arm_pairs.py)")
    if target is None:
        for c in rest:
            lines.append({"role": "unplaced", "name": "", "group": g, "parts": [c], "note": f"group {g} holds several incomplete chromosomes"})
            note("unplaced", cname(c), g, f"{clength(c)/1e6:.2f} Mb", "group holds several incomplete chromosomes")
    for fl in flags: note("FLAG", g, "", "", fl)
    for c in chs:
        if lcap(c) and rcap(c) and clength(c) < a.min_chrom:
            note("FLAG", g, cname(c), f"{clength(c)/1e6:.2f} Mb", "short chain capped at both ends: duplicated end or fold-back? (unloc)")
for i, ch in enumerate(chains):
    if not cg[i]: lines.append({"role": "unplaced", "name": "", "group": "", "parts": [ch], "note": ""})
# order: chromosomes by size, each followed by its unloc pieces; then unplaced by size
size = lambda ln: sum(clength(c) for c in ln["parts"])
chrom_lines = sorted([ln for ln in lines if ln["role"] == "chrom"], key=size, reverse=True)
out = []
for ln in chrom_lines:
    out.append(ln); out.extend(sorted([u for u in lines if u["role"] == "unloc" and u["name"].startswith(ln["name"] + "_unloc")], key=size, reverse=True))
unp = sorted([ln for ln in lines if ln["role"] == "unplaced"], key=size, reverse=True)
for k, ln in enumerate(unp, 1): ln["name"] = f"unplaced{k}"
out.extend(unp)

# JBAT .assembly: YaHS pieces (via the liftover AGP), split into fragments at the cuts
lift = a.liftover or a.assembly.rsplit(".assembly", 1)[0] + ".liftover.agp"
jb = []
for l in open(a.assembly):
    if l.startswith(">"): jb.append(l[1:].split()[0])
src = {}
for l in open(lift):
    f = l.rstrip("\n").split("\t")
    if l.startswith("#") or len(f) < 9 or f[4] != "W": continue
    if f[8] != "+": raise SystemExit(f"liftover piece {f[0]} is reversed on its contig; not supported")
    src[f[0]] = (f[5], int(f[6]) - 1, int(f[7]))
frag, idx, header = {}, 0, []
for name in jb:
    c, s, e = src[name]
    ps = [p for p in pieces if p[0] == c and p[1] >= s and p[2] <= e]
    if sum(plen(p) for p in ps) != e - s: raise SystemExit(f"cut pieces of {c} do not tile JBAT piece {name}")
    for k, p in enumerate(sorted(ps, key=lambda p: p[1]), 1):
        idx += 1; frag[p] = idx
        header.append(f">{name if len(ps) == 1 else f'{name}:::fragment_{k}'} {idx} {plen(p)}")
missing = [pid(p) for p in pieces if p not in frag]
if missing: raise SystemExit(f"pieces not in the JBAT assembly: {missing[:5]}")
with open(f"{a.prefix}.assembly", "w") as fh:
    fh.write("\n".join(header) + "\n")
    for ln in out:
        fh.write(" ".join(f"{'-' if o == '-' else ''}{frag[p]}" for c in ln["parts"] for p, o in c) + "\n")
# AGP (contig coordinates) and layout table
with open(f"{a.prefix}.agp", "w") as fa, open(f"{a.prefix}.layout.tsv", "w") as fl:
    fa.write("##agp-version\t2.1\n")
    fl.write("line\tname\trole\tgroup\tlength\tpieces\tcaps\tfirst_component\tlayout\tnote\n")
    for i, ln in enumerate(out, 1):
        x, k, comp = 0, 0, [(p, o) for c in ln["parts"] for p, o in c]
        for j, (p, o) in enumerate(comp):
            if j:
                k += 1; fa.write(f"{ln['name']}\t{x+1}\t{x+a.gap}\t{k}\tU\t{a.gap}\tscaffold\tyes\tproximity_ligation\n"); x += a.gap
            k += 1; fa.write(f"{ln['name']}\t{x+1}\t{x+plen(p)}\t{k}\tW\t{p[0]}\t{p[1]+1}\t{p[2]}\t{o}\n"); x += plen(p)
        caps = lcap(ln["parts"][0]) + rcap(ln["parts"][-1])
        p0 = comp[0][0]
        fl.write(f"{i}\t{ln['name']}\t{ln['role']}\t{ln['group']}\t{x}\t{len(comp)}\t{caps}\t{p0[0]}:{p0[1]+1}-{p0[2]}\t"
                 + " | ".join(cname(c) for c in ln["parts"]) + f"\t{ln['note']}\n")
with open(f"{a.prefix}.log.tsv", "w") as fh:
    fh.write("action\twhat\tsource_or_group\tverdict_or_size\treason\n" + "\n".join(log) + "\n")

# summary
ch = [ln for ln in out if ln["role"] == "chrom"]
capn = [lcap(ln["parts"][0]) + rcap(ln["parts"][-1]) for ln in ch]
bp = lambda role: sum(size(ln) for ln in out if ln["role"] == role) / 1e6
print(f"chromosomes: {len(ch)} ({sum(size(l) >= a.min_chrom for l in ch)} >= {a.min_chrom/1e6:g} Mb), {bp('chrom'):.1f} Mb; "
      f"telomere at both ends {capn.count(2)}, one {capn.count(1)}, none {capn.count(0)}")
print(f"unlocalized: {sum(l['role'] == 'unloc' for l in out)} pieces, {bp('unloc'):.1f} Mb; unplaced: {len(unp)} scaffolds, {bp('unplaced'):.1f} Mb")
print(f"joins made: {sum(r.startswith('join') for r in log)} ({sum(r.startswith('join') and chr(9) + 'chain_rule' + chr(9) in r for r in log)} "
      f"by the chain rule); telomere-pair joins at uncapped ends: "
      f"{sum(len(l['parts']) == 2 for l in ch)}; flags: {sum(r.startswith('FLAG') for r in log)}")
print(f"wrote {a.prefix}.assembly, .agp, .layout.tsv, .log.tsv")
