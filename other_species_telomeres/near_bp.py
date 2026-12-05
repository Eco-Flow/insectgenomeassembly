"""N runs (any length) and telomere repeat copies within +-150 kb of each breakpoint. Usage: python near_bp.py asm.fa seq:pos ..."""
import sys, gzip, re
fn, bps = sys.argv[1], [b.split(":") for b in sys.argv[2:]]
want = {s for s, p in bps}; S = {}
name, buf = None, []
with gzip.open(fn, "rt") as fh:
    for line in fh:
        if line[0] == ">":
            if name in want: S[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else: buf.append(line.strip())
if name in want: S[name] = "".join(buf)
for s, p in bps:
    p = int(p); b = max(0, p - 150000); seg = S[s][b:p + 150000]
    ns = [(m.start() + b, m.end() - m.start()) for m in re.finditer(r"[Nn]+", seg)]
    tel = [(m.start() + b) for m in re.finditer(r"(?i)TTGCGTCAGG|CCTGACGCAA", seg)]
    low = sum(c.islower() for c in seg) / len(seg)
    print(s, p, "N runs:", ns or "none", "| telomere copies:", len(tel), (min(tel), max(tel)) if tel else "", f"| lowercase {low:.0%}")
