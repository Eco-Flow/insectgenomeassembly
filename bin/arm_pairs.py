#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Step 6e, after pass 2: chromosome lines in different Hi-C groups that are the two arms of one chromosome.
The grouping (6b) merges groups only while their contact score is >= 3. Two arms separated by a long centromeric satellite,
which has no uniquely mapping reads, can score less and stay apart (V. crabro, 17 Nov 2026: the published chromosomes 1
and 2 each came out as two lines, grouping scores 2.2 and 2.8, though the published chromosome 2 is complete from
telomere to telomere and the karyotype has 25 chromosomes). Whole-line contact separates such pairs from neighbours:
  O/E    contacts between lines A and B over those expected from their trans totals (E = T_A * T_B / (2 * all trans));
         unrelated chromosomes give about 1;
  share  density between A and B (contacts per bp^2) over the lower of A's and B's own density at >= 2 Mb separation;
         how close to 'one chromosome' the pair looks.
Rule: A and B are one chromosome when O/E >= 2, share >= 0.25, >= 10,000 contacts between them, and each is the other's
only line that passes. Then, by their telomeres:
  - one telomere each: the two arms. Their groups are merged and pass 2 is run again, where the existing rule joins two
    one-capped chains of a group at their uncapped ends (telomeres outward);
  - one line capped at both ends (17 Nov 2026, B. juncea chr11 x chr28, decided with the user): Hi-C cannot say which of
    its ends meets the other line (the contact is even along both), so it goes in as an unlocalized piece of the other
    line's chromosome (--unloc-into for auto_curate.py), keeping both telomeres: same chromosome, position and
    orientation unknown;
  - anything else (both capped at both ends, or a line with none): reported, not changed.
On the final maps of the five genomes of November 2026 this selects only V. crabro's two pairs (chr07 x chr12: 3.40, 0.46;
chr04 x chr14: 2.65, 0.38). Not selected: B. juncea chr11 x chr28 (10.2, 0.80, but chr28 is capped at both ends: a capped
end is never joined), B. juncea chr44's pairs (3.5-6.3, share <= 0.15), V. germanica chr14 x chr25 (2.19, 0.09).
Only pairs unique on both sides (UU/UR/RU) are used. Unlocalized pieces count with their chromosome for O/E, not for share.
Usage: python3 arm_pairs.py mapped.pairs.gz curated.agp curated.layout.tsv grouping.groups.bed [--prefix arm_pairs]
Output: <prefix>.tsv (every pair of chromosome lines with O/E >= 1.5, and the verdict); <prefix>.groups.bed (the groups
file with each selected pair in one group) and <prefix>.unloc.tsv (for auto_curate.py --unloc-into), each written only
when needed.
"""
import argparse, gzip, bisect, collections
ap = argparse.ArgumentParser(); ap.add_argument("pairs"); ap.add_argument("agp"); ap.add_argument("layout"); ap.add_argument("groups")
ap.add_argument("--prefix", default="arm_pairs"); ap.add_argument("--min-oe", type=float, default=2.0)
ap.add_argument("--min-share", type=float, default=0.25); ap.add_argument("--min-contacts", type=int, default=10000)
ap.add_argument("--far", type=int, default=2000000)
a = ap.parse_args()
# lines: role and capped ends from the layout; chromosome of each unlocalized piece
role, caps, group, base, first = {}, {}, {}, {}, {}
for r in list(open(a.layout))[1:]:
    f = r.rstrip("\n").split("\t")
    if len(f) < 7: continue
    role[f[1]] = f[2]; caps[f[1]] = int(f[6]); group[f[1]] = f[3]; first[f[1]] = f[7]
    base[f[1]] = f[1].split("_unloc")[0] if f[2] in ("chrom", "unloc") else None
# contig position -> (line, position on the line), from the AGP
iv = collections.defaultdict(list); length = collections.Counter()
for l in open(a.agp):
    f = l.rstrip("\n").split("\t")
    if l.startswith("#") or len(f) < 9: continue
    length[f[0]] = max(length[f[0]], int(f[2]))
    if f[4] == "W": iv[f[5]].append((int(f[6]), int(f[7]), f[0], int(f[1]), f[8]))
starts = {}
for c in iv: iv[c].sort(); starts[c] = [x[0] for x in iv[c]]
def where(c, p):
    if c not in iv: return None, None
    i = bisect.bisect_right(starts[c], p) - 1
    if i < 0: return None, None
    s, e, obj, os_, o = iv[c][i]
    if p > e: return None, None
    return obj, (os_ + (p - s) if o == "+" else os_ + (e - p))
trans, T, far = collections.Counter(), collections.Counter(), collections.Counter()
op = gzip.open if a.pairs.endswith(".gz") else open
ix = (1, 2, 3, 4, 7)
with op(a.pairs, "rt") as fh:
    for line in fh:
        if line[0] == "#":
            if line.startswith("#columns:"):
                cols = line.split()[1:]; ix = tuple(cols.index(x) for x in ("chrom1", "pos1", "chrom2", "pos2", "pair_type"))
            continue
        f = line.rstrip("\n").split("\t")
        if f[ix[4]] not in ("UU", "UR", "RU"): continue
        o1, x1 = where(f[ix[0]], int(f[ix[1]])); o2, x2 = where(f[ix[2]], int(f[ix[3]]))
        if o1 is None or o2 is None: continue
        b1, b2 = base.get(o1), base.get(o2)
        if b1 is None or b2 is None: continue
        if b1 != b2:
            trans[tuple(sorted((b1, b2)))] += 1; T[b1] += 1; T[b2] += 1
        elif o1 == o2 == b1 and abs(x1 - x2) >= a.far:
            far[b1] += 1
tot = sum(trans.values())
L = lambda c: length[c]
own = {c: far[c] / ((L(c) - a.far) ** 2 / 2) if L(c) > a.far and far[c] else float("nan") for c in role if role[c] == "chrom"}
rows = []
for (p, q), v in trans.items():
    if role.get(p) != "chrom" or role.get(q) != "chrom": continue
    e = T[p] * T[q] / (2 * tot) if tot else 0
    oe = v / e if e else 0
    dens = v / (L(p) * L(q))
    lo = min(own[p], own[q])
    share = dens / lo if lo == lo and lo else float("nan")
    rows.append([p, q, oe, v, share])
def passes(r):   # the contact test alone
    p, q, oe, v, share = r
    return oe >= a.min_oe and share == share and share >= a.min_share and v >= a.min_contacts
partners = collections.Counter()
for r in rows:
    if passes(r): partners[r[0]] += 1; partners[r[1]] += 1
merges, unloc = [], []
with open(f"{a.prefix}.tsv", "w") as fh:
    fh.write("line_a\tline_b\tO/E\tcontacts\tshare_of_own_far_density\tcaps_a\tcaps_b\tverdict\n")
    for p, q, oe, v, share in sorted(rows, key=lambda r: -r[2]):
        if oe < 1.5: continue
        r = [p, q, oe, v, share]
        if passes(r) and partners[p] == 1 and partners[q] == 1:
            if caps[p] == 1 and caps[q] == 1:
                verdict = "two arms of one chromosome: joined at their uncapped ends"; merges.append((group[p], group[q]))
            elif sorted((caps[p], caps[q]))[1] == 2 and sorted((caps[p], caps[q]))[0] < 2:
                t2t, host = (p, q) if caps[p] == 2 else (q, p)
                verdict = f"one chromosome: {t2t} (capped at both ends) goes in as an unlocalized piece of {host}'s chromosome"
                unloc.append((first[t2t], first[host]))
                if group[t2t] != group[host]: merges.append((group[host], group[t2t]))
            else: verdict = "contact as one chromosome, but the telomeres fit no rule: not changed"
        elif passes(r): verdict = "passes, but a line has more than one such partner: not changed"
        else:
            why = []
            if oe < a.min_oe: why.append(f"O/E < {a.min_oe:g}")
            if not (share == share and share >= a.min_share): why.append(f"share < {a.min_share:g}")
            if v < a.min_contacts: why.append(f"< {a.min_contacts} contacts")
            verdict = "not arms: " + ", ".join(why)
        fh.write(f"{p}\t{q}\t{oe:.2f}\t{v}\t{share:.2f}\t{caps[p]}\t{caps[q]}\t{verdict}\n")
print(f"chromosome-line pairs: {len(rows)}; O/E >= {a.min_oe:g}: {sum(r[2] >= a.min_oe for r in rows)}; "
      f"groups merged: {len(merges)}; lines made unlocalized: {len(unloc)}"
      + "".join(f"\n  group {x} + {y}" for x, y in merges) + "".join(f"\n  {x} into the chromosome of {y}" for x, y in unloc))
if unloc:
    with open(f"{a.prefix}.unloc.tsv", "w") as out:
        for x, y in unloc: out.write(f"{x}\t{y}\n")
if merges:
    to = {}
    for x, y in merges: to[y] = x
    with open(f"{a.prefix}.groups.bed", "w") as out:
        for l in open(a.groups):
            f = l.rstrip("\n").split("\t")
            if len(f) > 3:
                g = f[3].rstrip("*"); star = f[3][len(g):]
                if g in to: f[3] = to[g] + star
            out.write("\t".join(f) + "\n")
