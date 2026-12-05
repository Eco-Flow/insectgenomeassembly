"""Genome size from a k-mer histogram (meryl histogram: count <tab> number of distinct k-mers), keeping all k-mers,
including the very high-copy satellite that model-based estimates tend to drop.

size = (total k-mer occurrences above the error trough) / (homozygous peak coverage)

The script reports both peaks it finds. In a diploid, the heterozygous peak sits at about half the homozygous one;
the size must be divided by the homozygous peak. Check against the GenomeScope2 plot and pass --hom-peak if needed.
Usage: python3 genome_size_from_hist.py reads.hist [--hom-peak N]
"""
import sys, argparse
ap = argparse.ArgumentParser(); ap.add_argument("hist"); ap.add_argument("--hom-peak", type=int)
a = ap.parse_args()
h = {}
for line in open(a.hist):
    f = line.split()
    if len(f) >= 2 and f[0].isdigit(): h[int(f[0])] = int(f[1])
xs = sorted(h)
def sm(c):  # 5-point moving average
    return sum(h.get(c + d, 0) for d in range(-2, 3)) / 5
trough = next(c for c in xs[2:] if sm(c) <= sm(c + 1) and sm(c) <= sm(c - 1))
peaks = [c for c in xs if trough < c < 2000 and sm(c) >= sm(c - 1) and sm(c) > sm(c + 1) and sm(c) > 0.05 * max(sm(x) for x in xs if x > trough)]
peaks = sorted(peaks, key=sm, reverse=True)[:2]
total = sum(c * n for c, n in h.items() if c > trough)
if a.hom_peak: hom = a.hom_peak
elif len(peaks) == 2 and 1.7 < max(peaks) / min(peaks) < 2.3: hom = max(peaks)   # het + hom pair
else: hom = peaks[0]
print(f"error trough at {trough}x; peaks found: {sorted(peaks)} (highest first by height: {peaks})")
print(f"homozygous peak used: {hom}x")
print(f"total k-mers above trough: {total/1e9:.2f} G")
print(f"genome size estimate (all k-mers / homozygous peak): {total/hom/1e6:.1f} Mb")
high = sum(c * n for c, n in h.items() if c > 10 * hom)
print(f"k-mers at >10x the homozygous peak (high-copy repeats): {high/hom/1e6:.1f} Mb of the estimate")
