"""For each internal telomere array at a gap: which side of the nearest gap it sits on, and whether it points into the gap
(G-rich '+' array just before a gap = a contig's right-end telomere; C-rich '-' just after = a left-end telomere).
Gaps flanked by facing arrays on both sides = telomere-to-telomere joins.
Usage: python3 gap_facing.py assembly.fa arrays.bed"""
import sys, gzip, re
fn, bedf = sys.argv[1:3]; op = gzip.open if fn.endswith(".gz") else open
want = {}
for l in open(bedf):
    c, b, e, kind, ln, st = l.split()
    if kind == "internal_at_gap": want.setdefault(c, []).append((int(b), int(e), st))
gaps = {}
name, buf = None, []
def scan(n, b):
    if n in want: gaps[n] = [(m.start(), m.end()) for m in re.finditer(r"N{10,}", "".join(b).upper())]
with op(fn, "rt") as fh:
    for line in fh:
        if line[0] == ">":
            if name: scan(name, buf)
            name, buf = line[1:].split()[0], []
        else: buf.append(line.strip())
scan(name, buf)
facing = away = 0; per_gap = {}
for c, arrs in want.items():
    for b, e, st in arrs:
        g = min(gaps[c], key=lambda g: min(abs(g[0] - e), abs(b - g[1])))
        side = "before" if abs(g[0] - e) <= abs(b - g[1]) else "after"
        f = (side == "before" and st == "+") or (side == "after" and st == "-")
        facing += f; away += not f
        per_gap.setdefault((c, g), []).append((side, f))
both = sum(1 for v in per_gap.values() if {s for s, f in v if f} == {"before", "after"})
print(f"internal arrays at gaps {facing + away}\tpointing into the gap {facing}\tpointing away {away}"
      f"\tgaps involved {len(per_gap)}\tgaps with facing arrays on both sides {both}")
