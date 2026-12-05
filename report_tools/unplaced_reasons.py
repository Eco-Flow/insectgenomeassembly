"""Why each sequence outside the chromosomes is there: one reason per unplaced piece, first rule it fails.
Usage: python3 unplaced_reasons.py report_bundle_dir [out.tsv]"""
import sys, csv, collections, statistics

B = sys.argv[1]
def rows(p):
    with open(f"{B}/{p}") as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))

grp = {r["contig"]: r for r in rows("06b_grouping/grouping.contigs.tsv")}
cop = {r["unplaced"]: r for r in rows("06e_curated/unplaced_copies.tsv")}
lay = rows("06e_curated/curated.layout.tsv")
clen = {}
for l in open(f"{B}/04_omnic/contigs.genome"):
    c, L = l.split()[:2]; clen[c] = int(L)

def key_forms(comp):
    c, rng = comp.rsplit(":", 1)
    s, e = map(int, rng.split("-"))
    forms = [comp, f"{c}:{s}-{e}"]
    if s == 1 and e == clen.get(c): forms.append(c)
    return forms

def lookup(d, comp):
    for k in key_forms(comp):
        if k in d: return d[k]
    return None

out = []
for r in lay:
    if r["role"] not in ("unplaced", "unloc"): continue
    comp = r["first_component"]; L = int(r["length"])
    g = lookup(grp, comp); u = lookup(cop, comp)
    sat = float(u["satellite_%"]) if u else (float(g["satellite_%"]) if g else float("nan"))
    if r["role"] == "unloc":
        why = "unlocalized: in a chromosome's Hi-C group, position not supported by a tested join"
    elif u and u["verdict"] == "satellite":
        why = "satellite (< 20 kb outside the satellite)"
    elif u and u["verdict"] in ("copy", "partly a copy"):
        why = "copy of placed sequence (>= 30% covered)"
    elif g is None:
        why = "not in grouping table"
    elif g["status"] != "unassigned":
        why = "in a group, left out by the layout rules"
    elif int(g["contacts_to_best"]) < 50:
        why = "too few unique Hi-C contacts (< 50 to any group)"
    elif float(g["score_best"]) < 3:
        why = "no group stands out (best score < 3)"
    elif float(g["score_best"]) < 2 * float(g["score_second"]):
        why = "two groups compete (best < 2x second)"
    else:
        why = "unassigned (rounding at a threshold)"
    out.append(dict(name=r["name"], role=r["role"], comp=comp, length=L, why=why, sat=sat,
                    nonsat_kb=float(u["non_satellite_kb"]) if u else float("nan"),
                    caps=r["caps"], cov=float(g["coverage_factor"]) if g else float("nan"),
                    contacts=int(g["contacts_to_best"]) if g else -1,
                    score=float(g["score_best"]) if g else float("nan"),
                    old=g["old"] if g else "", verdict=u["verdict"] if u else ""))

tally = collections.defaultdict(lambda: [0, 0, 0.0, []])
for o in out:
    t = tally[o["why"]]; t[0] += 1; t[1] += o["length"]
    t[2] += o["nonsat_kb"] if o["nonsat_kb"] == o["nonsat_kb"] else 0
    t[3].append(o["cov"])
print("reason\tn\tMb\tnon-satellite Mb\tmedian coverage factor\t>=1 Mb\t100 kb-1 Mb\t<100 kb")
for k, (n, bp, ns, cv) in sorted(tally.items(), key=lambda kv: -kv[1][1]):
    big = sum(1 for o in out if o["why"] == k and o["length"] >= 1e6)
    mid = sum(1 for o in out if o["why"] == k and 1e5 <= o["length"] < 1e6)
    sm = sum(1 for o in out if o["why"] == k and o["length"] < 1e5)
    cv = [c for c in cv if c == c]
    print(f"{k}\t{n}\t{bp/1e6:.1f}\t{ns/1e3:.1f}\t{statistics.median(cv) if cv else float('nan'):.2f}\t{big}\t{mid}\t{sm}")
caps = [o for o in out if o["role"] == "unplaced" and o["caps"] not in ("0", "")]
print(f"unplaced pieces with a telomere cap: {len(caps)} ({sum(o['length'] for o in caps)/1e6:.1f} Mb)")
if len(sys.argv) > 2:
    with open(sys.argv[2], "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(out)
