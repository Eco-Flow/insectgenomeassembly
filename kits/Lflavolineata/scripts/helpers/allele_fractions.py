"""Minor-allele fractions at variable sites, from `samtools mpileup` output on stdin (step 3b).

One diploid individual: a variable site is heterozygous, so about half the reads carry each allele (one peak near 0.5,
a little below it because reads with the other allele map slightly less well).
DNA from several individuals: alleles at other fractions. In Hymenoptera, sisters share their father's whole genome and
each carries one of their mother's two copies, so a pool of sisters has three haplotypes at about 50%, 25% and 25% of
the reads: peaks near 0.5 (father differs from both maternal copies) and near 0.25 (the maternal copies differ).
Fractions below ~0.08 are mostly sequencing errors.

Usage: samtools mpileup -f ref.fa ... | python3 allele_fractions.py [--depth-min 35] [--depth-max 75] [--min-count 3]
"""
import sys, re, argparse

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--depth-min", type=int, default=35, help="sites with fewer reads are skipped [35]")
ap.add_argument("--depth-max", type=int, default=75, help="sites with more reads (collapsed repeats) are skipped [75]")
ap.add_argument("--min-count", type=int, default=3, help="reads needed for the minor allele [3]")
ap.add_argument("--bin", type=float, default=0.025, help="histogram bin width [0.025]")
a = ap.parse_args()

ends = re.compile(r"\^.|\$")
indel = re.compile(r"[+-](\d+)")
nb = int(round(0.5 / a.bin)); hist = [0] * nb; sites = var = 0


def drop_indels(s):
    out, i = [], 0
    while i < len(s):
        m = indel.match(s, i)
        if m:
            i = m.end() + int(m.group(1)); continue
        out.append(s[i]); i += 1
    return "".join(out)


for line in sys.stdin:
    f = line.rstrip("\n").split("\t")
    if len(f) < 5:
        continue
    s = ends.sub("", f[4])
    if "+" in s or "-" in s:
        s = drop_indels(s)
    counts = [s.count(".") + s.count(",")] + [s.count(b) + s.count(b.lower()) for b in "ACGT"]
    depth = sum(counts)
    if depth < a.depth_min or depth > a.depth_max:
        continue
    sites += 1
    counts.sort(reverse=True)
    if counts[1] < a.min_count:
        continue
    var += 1
    hist[min(int(counts[1] / (counts[0] + counts[1]) / a.bin), nb - 1)] += 1

print(f"sites with {a.depth_min}-{a.depth_max} reads: {sites:,}; variable (minor allele in >= {a.min_count} reads): "
      f"{var:,} ({100 * var / max(sites, 1):.3f}% of sites)")
print("minor_allele_fraction\tsites")
top = max(hist) or 1
for i, h in enumerate(hist):
    print(f"{i * a.bin:.3f}-{(i + 1) * a.bin:.3f}\t{h}\t{'#' * round(60 * h / top)}")
band = lambda lo, hi: sum(h for i, h in enumerate(hist) if lo <= i * a.bin < hi)
real = band(0.075, 0.5) or 1
print(f"\nof variable sites at fractions >= 0.075: 0.075-0.175 {100 * band(0.075, 0.175) / real:.1f}%, "
      f"0.175-0.35 {100 * band(0.175, 0.35) / real:.1f}%, 0.35-0.5 {100 * band(0.35, 0.5) / real:.1f}%")
print("one diploid wasp: most sites at 0.35-0.5; a pool of sisters: a second peak near 0.25")
