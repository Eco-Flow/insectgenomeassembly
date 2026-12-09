#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""A second version of the final assembly, with each unlocalized piece joined to its chromosome at its most likely
place: the curation's best guess, for review, beside the final assembly, which stays as it is.

Why. The curation joins pieces only where the Hi-C contacts pass its tests, and leaves the rest of a chromosome's
Hi-C group as unlocalized pieces (chrNN_unloc_N: on that chromosome, position or orientation unknown). A piece can fail
the tests for want of contacts rather than for contrary evidence: for example a small piece with a telomere, or a large
one whose join has a stretch of unmappable sequence at it. This version makes those joins anyway, at the place the
contacts point to, and says for each how strong the evidence is. Nothing here changes the final assembly or the
curation's rules.

Rules, per chromosome (chrNN) and its unlocalized pieces (chrNN_unloc_N) of --min-piece bp or more:
  telomeres   a sequence end is capped when a telomere array of --min-telomere bp or more faces out within 10 kb of it
              (the final assembly's telomere BED; the curation's rule). Telomeres stay chromosome ends: nothing is
              joined at a capped end, and a piece with a telomere goes in with its telomere facing out.
  windows     contacts are counted between the terminal windows of two ends: up to --window bp, at most half the
              sequence (as the chain rule). After a join, the chromosome's end window is the end of the joined
              sequence.
  1. pieces with no telomere first, as these can go between the chromosome and a piece with a telomere: of every free
     chromosome end, every piece and both orientations, the join with the most contacts between the chromosome's end
     window and the window of the piece end that would touch it; again until no piece is left with a contact.
  2. then pieces with one telomere, whose telomere fixes the orientation: of every free chromosome end and every piece,
     the join with the most contacts between the chromosome's end window and the whole piece. The chromosome end is then
     capped, so a second piece with a telomere can go only at the other end.
  not joined  pieces with telomeres at both ends; pieces with no contact with a free chromosome end; pieces of a
              chromosome with telomeres at both ends (they belong inside it, which this version does not try).
Each join is reported with its contacts and those of the next-best place for the same piece, so the strength of the
evidence can be judged: a few contacts, or a next best close to the best, mean the order or orientation may be wrong.
Joins are made with a --gap bp gap (as the final assembly). Sequence names stay those of the final assembly.

Usage: joined_assembly.py final.fa final.agp final.names.tsv final.telomeres.bed final_links.txt
       [--min-piece 50000] [--window 1000000] [--min-telomere 2000] [--gap 100] [--prefix joined]
  final_links.txt: Hi-C contacts on the final assembly, as YaHS's 'juicer pre' writes them (8 columns:
  strand1 seq1 pos1 frag1 strand2 seq2 pos2 frag2)
Output: <prefix>.joins.tsv (every piece considered, joined or not, with the evidence); if any piece is joined,
        <prefix>.joined.fa, <prefix>.joined.agp (as final.agp) and <prefix>.joined.sizes; a summary on stdout
"""
import argparse, collections, gzip, re, sys

ap = argparse.ArgumentParser()
for x in ("fasta", "agp", "names", "telomeres", "links"): ap.add_argument(x)
ap.add_argument("--min-piece", type=int, default=50000)
ap.add_argument("--window", type=int, default=1000000)
ap.add_argument("--min-telomere", type=int, default=2000)
ap.add_argument("--gap", type=int, default=100)
ap.add_argument("--prefix", default="joined")
a = ap.parse_args()

# ---- the final assembly: names, lengths, families (a chromosome and its unlocalized pieces)
order, length = [], {}
for i, l in enumerate(open(a.names)):
    f = l.rstrip("\n").split("\t")
    if i == 0 or len(f) < 3: continue
    order.append(f[0]); length[f[0]] = int(f[2])
CHROM, UNLOC = re.compile(r"chr\d+$"), re.compile(r"(chr\d+)_unloc_\d+$")
pieces = collections.defaultdict(list)                  # chromosome -> its unlocalized pieces
for n in order:
    m = UNLOC.match(n)
    if m and m.group(1) in length: pieces[m.group(1)].append(n)
family = {c: c for c in pieces}
for c, ps in pieces.items():
    for p in ps: family[p] = c

# ---- telomere caps (contig_telomeres.py's BED: name start end kind length strand; + is G-rich)
cap = collections.defaultdict(set)
for l in open(a.telomeres):
    f = l.rstrip("\n").split("\t")
    if len(f) < 6 or int(f[4]) < a.min_telomere: continue
    if f[3] == "left_end" and f[5] == "-": cap[f[0]].add("L")
    if f[3] == "right_end" and f[5] == "+": cap[f[0]].add("R")

# ---- Hi-C contacts with at least one side on an unlocalized piece, within a family
contacts = collections.defaultdict(list)                # (seq a, seq b), a < b -> [(pos a, pos b)]
op = gzip.open if a.links.endswith(".gz") else open
with (op(a.links, "rt") if pieces else open("/dev/null")) as fh:   # no piece: nothing to read
    for l in fh:
        if "_unloc_" not in l: continue
        f = l.split()
        s1, p1, s2, p2 = f[1], int(f[2]), f[5], int(f[6])
        if s1 == s2 or s1 not in family or family.get(s2) != family[s1]: continue
        if s1 < s2: contacts[(s1, s2)].append((p1, p2))
        else: contacts[(s2, s1)].append((p2, p1))

def count(x, y):
    """Contacts between two sets of windows, each [(seq, start, end)] with 1-based inclusive coordinates."""
    n = 0
    for s1, b1, e1 in x:
        for s2, b2, e2 in y:
            if s1 == s2: continue
            if s1 < s2:
                n += sum(1 for p, q in contacts.get((s1, s2), ()) if b1 <= p <= e1 and b2 <= q <= e2)
            else:
                n += sum(1 for q, p in contacts.get((s2, s1), ()) if b1 <= p <= e1 and b2 <= q <= e2)
    return n

def win(seq, end, size=None):
    """The terminal window of one end of a single sequence."""
    w = min(a.window, length[seq] // 2) if size is None else size
    return [(seq, 1, w)] if end == "L" else [(seq, length[seq] - w + 1, length[seq])]

def chain_len(chain):
    return sum(length[s] for s, _ in chain) + a.gap * (len(chain) - 1)

def chain_win(chain, end):
    """The terminal window of a chain [(seq, orientation)]: up to --window bp of sequence, at most half the chain."""
    left = min(a.window, chain_len(chain) // 2)
    out = []
    for s, o in (chain if end == "L" else reversed(chain)):
        if left <= 0: break
        take = min(left, length[s])
        # the chain's left end is the sequence's left end when it is forward ('+'), its right end otherwise
        side = ("L" if o == "+" else "R") if end == "L" else ("R" if o == "+" else "L")
        out += win(s, side, take)
        left -= take
    return out

def chain_caps(chain):
    first, o1 = chain[0]
    last, o2 = chain[-1]
    caps = set()
    if ("L" if o1 == "+" else "R") in cap[first]: caps.add("L")
    if ("R" if o2 == "+" else "L") in cap[last]: caps.add("R")
    return caps

def place(chain, end, piece, facing):
    """The chain with the piece joined at its end, the piece's 'facing' end touching the chain."""
    if end == "R": return chain + [(piece, "+" if facing == "L" else "-")]
    return [(piece, "+" if facing == "R" else "-")] + chain

ENDNAME = {"L": "start", "R": "end"}
rows, chains, warnings = [], {}, []
for c in [n for n in order if n in pieces]:
    chain = [(c, "+")]
    todo = [p for p in pieces[c]]
    notes = {}
    for p in list(todo):
        if length[p] < a.min_piece:
            notes[p] = f"shorter than {a.min_piece // 1000} kb: too few Hi-C contacts to place it"
        elif len(cap[p]) == 2:
            notes[p] = "telomeres at both ends: not joined"
        if p in notes: todo.remove(p)
    joined = []
    for phase in (0, 1):            # 0: pieces with no telomere; 1: pieces with one
        while True:
            free = [e for e in "LR" if e not in chain_caps(chain)]
            cands = []
            for p in [p for p in todo if len(cap[p]) == phase]:
                for e in free:
                    facings = [f for f in "LR" if f not in cap[p]]
                    for f in facings:
                        n = count(chain_win(chain, e), win(p, f) if phase == 0 else [(p, 1, length[p])])
                        cands.append((n, length[p], p, e, f))
            if not cands: break
            cands.sort(key=lambda x: (-x[0], -x[1], x[2], x[3], x[4]))
            n, _, p, e, f = cands[0]
            if n == 0: break
            others = [x for x in cands[1:] if x[2] == p]
            nxt = others[0] if others else None
            # for a piece with a telomere: do the contacts of its two halves agree with the orientation it gets?
            agree = ""
            if phase == 1:
                inner, outer = count(chain_win(chain, e), win(p, f)), count(chain_win(chain, e), win(p, "R" if f == "L" else "L"))
                if outer > inner:
                    agree = (f"Hi-C contacts favour the other orientation ({outer} vs {inner} contacts), which would put "
                             "the telomere inside the chromosome: the telomere decides")
            chain = place(chain, e, p, f)
            todo.remove(p)
            joined.append(p)
            how = "Hi-C contacts choose the end and orientation" if phase == 0 else \
                "its telomere sets the orientation; Hi-C contacts choose the end"
            if nxt is None:
                how += "; no other place was possible"
            rows.append([c, p, length[p], len(cap[p]), "yes", ENDNAME[e], "+" if (e == "R") == (f == "L") else "-",
                         n, nxt[0] if nxt else "NA",
                         f"{ENDNAME[nxt[3]]}, {'+' if (nxt[3] == 'R') == (nxt[4] == 'L') else '-'}" if nxt else "NA",
                         "; ".join(x for x in (how, agree) if x)])
    for p in todo:
        if not [e for e in "LR" if e not in chain_caps(chain)]:
            notes[p] = "the chromosome has telomeres at both ends: the piece belongs inside it, which this version does not try"
        else:
            notes[p] = "no Hi-C contact with a free end of the chromosome"
    for p in pieces[c]:
        if p in notes:
            rows.append([c, p, length[p], len(cap[p]), "no", "NA", "NA", "NA", "NA", "NA", notes[p]])
    if joined:
        chains[c] = chain
        caps = chain_caps(chain)
        warnings.append(f"{c}: {', '.join(joined)} joined; telomeres at {len(caps)} of 2 ends")

# ---- outputs
hdr = ["chromosome", "piece", "piece_length", "piece_telomeres", "joined", "at_chromosome", "piece_orientation",
       "contacts", "contacts_next_best", "next_best_place", "note"]
with open(f"{a.prefix}.joins.tsv", "w") as out:
    out.write("# The joined version of the final assembly: each unlocalized piece of 50 kb or more joined to its\n"
              .replace("50 kb", f"{a.min_piece // 1000} kb"))
    out.write("# chromosome where the Hi-C contacts point. These joins did not pass the curation's tests: the order or\n")
    out.write("# orientation of a joined piece may be wrong. 'contacts' supports the place chosen, 'contacts_next_best'\n")
    out.write("# the best other place for the same piece; few contacts, or a next best close to the best, mean weak\n")
    out.write("# evidence. Check each join on the joined contact map before using this version.\n")
    out.write("\t".join(hdr) + "\n")
    for r in rows: out.write("\t".join(map(str, r)) + "\n")

njoined = sum(1 for r in rows if r[4] == "yes")
if njoined:
    seqs, name, buf = {}, None, []
    op = gzip.open if a.fasta.endswith(".gz") else open
    with op(a.fasta, "rt") as fh:
        for l in fh:
            if l.startswith(">"):
                if name: seqs[name] = "".join(buf)
                name, buf = l[1:].split()[0], []
            else: buf.append(l.strip())
    if name: seqs[name] = "".join(buf)
    agp = collections.defaultdict(list)
    for l in open(a.agp):
        if l.startswith("#") or not l.strip(): continue
        f = l.rstrip("\n").split("\t")
        agp[f[0]].append(f)
    comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    inside = {p for c, ch in chains.items() for p, _ in ch if p != c}     # pieces now inside a chromosome
    out_order = [n for n in order if n not in inside]
    with open(f"{a.prefix}.joined.fa", "w") as fa, open(f"{a.prefix}.joined.agp", "w") as ag, \
            open(f"{a.prefix}.joined.sizes", "w") as sz:
        for n in out_order:
            chain = chains.get(n, [(n, "+")])
            parts, rows_out = [], []
            for i, (s, o) in enumerate(chain):
                if i:
                    parts.append("N" * a.gap)
                    rows_out.append(["U", str(a.gap), "scaffold", "yes", "proximity_ligation"])
                parts.append(seqs[s] if o == "+" else seqs[s].translate(comp)[::-1])
                srows = agp[s] if o == "+" else list(reversed(agp[s]))
                for f in srows:
                    g = f[4:]
                    if f[4] not in ("N", "U") and o == "-":
                        g = g[:4] + [{"+": "-", "-": "+"}.get(g[4], g[4])]
                    rows_out.append(g)
            seq = "".join(parts)
            fa.write(f">{n}\n")
            for i in range(0, len(seq), 80): fa.write(seq[i:i + 80] + "\n")
            sz.write(f"{n}\t{len(seq)}\n")
            pos = 0
            for k, g in enumerate(rows_out, 1):
                size = int(g[1]) if g[0] in ("N", "U") else int(g[3]) - int(g[2]) + 1
                ag.write("\t".join([n, str(pos + 1), str(pos + size), str(k)] + g) + "\n")
                pos += size
            if pos != len(seq): sys.exit(f"{n}: AGP length {pos} differs from the sequence's, {len(seq)}")

print(f"unlocalized pieces: {sum(len(v) for v in pieces.values())} on {len(pieces)} chromosomes; joined: {njoined}")
for w in warnings: print(w)
