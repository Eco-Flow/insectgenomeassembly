#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Step 6 rule: the genome's satellites, from the contigs' own tandem repeats (no reference, no earlier assembly).
Input: contigs.trf_periods.tsv (step 6: period, arrays >= 2 kb, total bp in them, from TRF) and the contig lengths.
Rule (16 Nov 2026, several families allowed):
  - take the period P with the most sequence in arrays >= 2 kb; if a shorter related period (P/2, P/3, P/4, +-3%) holds
    at least 20% of P's sequence, that is the unit instead. Its family is every period within +-3% of the unit times
    1/4, 1/3, 1/2, 1, 2, 3 or 4 (TRF reports one array at several of them);
  - keep the family if it holds >= 1% of the contigs; take it out of the table and repeat with what is left;
  - the telomere repeat (its unit and twice it) is never a satellite.
The ranges are each kept family's unit, 2x, 3x and 4x, each +-3% (lower bound rounded from 0.97x, upper from 1.03x). The
satellite track marks sequence with no uniquely mapping Hi-C reads, which the layout must not read as missing contact.
Checked on the tables of four genomes: P. dominula 169 bp, V. germanica 165 bp (each one family; the next family under
0.2% of the contigs) and L. flavolineata 308 bp, as set by hand, plus a second family at 108 bp (4.7 Mb, 1.4%) that the
L. flavolineata kit did not use. V. crabro has an AT-rich repeat that TRF reports at many multiples of 3 bp and a 341-bp
satellite, each well over 1%; the first version of this rule (one family that must hold 5x any other) set none there.
Usage: python3 choose_satellite.py contigs.trf_periods.tsv contigs.genome --telomere TTGCGTCAGGG [--out satellite_choice.sh]
Output: the families on stdout; SAT_RANGES=... and SAT_NAME=... in --out (both empty when there is no satellite)
"""
import argparse
ap = argparse.ArgumentParser(); ap.add_argument("periods"); ap.add_argument("lengths")
ap.add_argument("--telomere", default=""); ap.add_argument("--out")
ap.add_argument("--min-share", type=float, default=0.01); ap.add_argument("--max-families", type=int, default=12)
a = ap.parse_args()
tot = sum(int(l.split()[1]) for l in open(a.lengths) if l.strip())
rows = {}
for l in open(a.periods):
    f = l.split()
    if len(f) >= 3 and f[0].isdigit(): rows[int(f[0])] = rows.get(int(f[0]), 0) + int(f[2])
tl = len(a.telomere)
for p in [p for p in rows if tl and p in (tl, 2 * tl)]: del rows[p]
near = lambda q, x: abs(q - x) <= 0.03 * x
related = lambda q, u: any(near(q, u * k) for k in (0.25, 1 / 3, 0.5, 1, 2, 3, 4))
fams = []
while rows and len(fams) < a.max_families:
    p = max(rows, key=rows.get); top = rows[p]; u = p
    for k in (4, 3, 2):   # a shorter unit that TRF also reports, with a good share of the top period's sequence
        sub = [q for q in rows if near(q, p / k) and rows[q] >= 0.2 * top]
        if sub: u = min(sub); break
    members = [q for q in rows if related(q, u)]
    bp = sum(rows[q] for q in members)
    for q in members: del rows[q]
    if bp < a.min_share * tot:
        if top < 0.25 * a.min_share * tot: break   # the rest are smaller still
        continue
    fams.append((u, bp, sorted(members)))
def write(rng, name):
    if a.out:
        with open(a.out, "w") as fh:
            fh.write(f"# written by step 6 (helpers/choose_satellite.py)\nSAT_RANGES={rng}\nSAT_NAME={name}\n")
if not fams:
    print(f"no tandem-repeat family holds >= {100 * a.min_share:g}% of the {tot / 1e6:.1f} Mb of contigs: no satellite")
    write("", ""); raise SystemExit
for u, bp, m in fams:
    print(f"satellite family {u} bp: {bp / 1e6:.2f} Mb in arrays >= 2 kb ({100 * bp / tot:.1f}% of {tot / 1e6:.1f} Mb; "
          f"periods {', '.join(map(str, m))}; TRF reports some arrays at several periods, so families can overlap)")
rng = ",".join(f"{round(0.97 * u * k)}-{round(1.03 * u * k)}" for u, _, _ in fams for k in (1, 2, 3, 4))
name = "sat" + "+".join(str(u) for u, _, _ in fams)
print(f"SAT_RANGES={rng}\nSAT_NAME={name}")
write(rng, name)
