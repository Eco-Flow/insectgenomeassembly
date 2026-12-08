#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Genome size from a k-mer histogram, keeping every k-mer.

Model-based estimates (GenomeScope2) tend to drop very high-copy sequence such as satellite
arrays. This estimate keeps it:

    size = (total k-mer occurrences above the error trough) / (homozygous peak coverage)

The input is a meryl histogram: count <tab> number of distinct k-mers. In a diploid the
heterozygous peak sits at about half the homozygous one, and the size must be divided by the
homozygous peak, so the script reports both peaks it finds. Check the choice against the
GenomeScope2 plot and pass --hom-peak if needed.

Usage: genome_size_from_hist.py reads.hist [--hom-peak N]
"""

import argparse
import sys


def read_histogram(path):
    hist = {}
    with open(path) as handle:
        for line in handle:
            fields = line.split()
            if len(fields) >= 2 and fields[0].isdigit():
                hist[int(fields[0])] = int(fields[1])
    return hist


def smoothed(hist, count):
    """Five-point moving average of the histogram at one count."""
    return sum(hist.get(count + d, 0) for d in range(-2, 3)) / 5


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("hist", help="meryl histogram")
    parser.add_argument("--hom-peak", type=int, help="homozygous peak coverage, if the automatic choice is wrong")
    args = parser.parse_args()

    hist = read_histogram(args.hist)
    counts = sorted(hist)
    if len(counts) < 5:
        sys.exit(f"Too few rows in {args.hist} to find the error trough and peaks")

    trough = next(
        (c for c in counts[2:] if smoothed(hist, c) <= smoothed(hist, c + 1) and smoothed(hist, c) <= smoothed(hist, c - 1)),
        None,
    )
    if trough is None:
        sys.exit(f"No error trough found in {args.hist}")

    tallest = max(smoothed(hist, c) for c in counts if c > trough)
    peaks = [
        c
        for c in counts
        if trough < c < 2000
        and smoothed(hist, c) >= smoothed(hist, c - 1)
        and smoothed(hist, c) > smoothed(hist, c + 1)
        and smoothed(hist, c) > 0.05 * tallest
    ]
    peaks = sorted(peaks, key=lambda c: smoothed(hist, c), reverse=True)[:2]
    if not peaks and not args.hom_peak:
        sys.exit(f"No coverage peak found in {args.hist}; pass --hom-peak")

    total = sum(c * n for c, n in hist.items() if c > trough)
    if args.hom_peak:
        hom = args.hom_peak
    elif len(peaks) == 2 and 1.7 < max(peaks) / min(peaks) < 2.3:  # heterozygous + homozygous pair
        hom = max(peaks)
    else:
        hom = peaks[0]

    print(f"error trough at {trough}x; peaks found: {sorted(peaks)} (highest first by height: {peaks})")
    print(f"homozygous peak used: {hom}x")
    print(f"total k-mers above trough: {total / 1e9:.2f} G")
    print(f"genome size estimate (all k-mers / homozygous peak): {total / hom / 1e6:.1f} Mb")
    high = sum(c * n for c, n in hist.items() if c > 10 * hom)
    print(f"k-mers at >10x the homozygous peak (high-copy repeats): {high / hom / 1e6:.1f} Mb of the estimate")


if __name__ == "__main__":
    main()
