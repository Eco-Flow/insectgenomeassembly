#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Fraction of bases covered by k-mers of a satellite monomer (both strands), for an assembly or for reads.

Run the same script on an assembly and on a sample of the reads: because the metric is identical, the two fractions
are directly comparable (exact k-mers miss diverged copies equally in both).
  reads fraction ~= assembly fraction -> the assembly represents the satellite in proportion
  reads fraction <  assembly fraction -> the assembly over-represents it (e.g. retained haplotigs)
  reads fraction >  assembly fraction -> arrays are collapsed; the genome holds even more satellite

Usage: satellite_kmer_fraction.py satellite_consensus.fa input.fa|fq[.gz] [--every N] [--max-reads N] [--k 12]
  --every N : use every Nth read or sequence, to sample reads quickly
"""

import argparse
import gzip


def records(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        first = handle.readline()
        if first.startswith("@"):
            line = first
            while line:
                seq = handle.readline().strip()
                handle.readline()
                handle.readline()
                yield line[1:].split()[0], seq.upper()
                line = handle.readline()
        elif first.startswith(">"):
            name, buf = first[1:].split()[0], []
            for line in handle:
                if line.startswith(">"):
                    yield name, "".join(buf).upper()
                    name, buf = line[1:].split()[0], []
                else:
                    buf.append(line.strip())
            yield name, "".join(buf).upper()


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("satellite", help="FASTA of one satellite monomer")
    parser.add_argument("input", help="assembly (FASTA) or reads (FASTQ), optionally gzipped")
    parser.add_argument("--every", type=int, default=1)
    parser.add_argument("--max-reads", type=int, default=0)
    parser.add_argument("--k", type=int, default=12)
    args = parser.parse_args()

    complement = str.maketrans("ACGTN", "TGCAN")
    with open(args.satellite) as handle:
        monomer = "".join(line.strip() for line in handle if not line.startswith(">")).upper()
    circular = monomer + monomer[: args.k - 1]
    kmers = {circular[i : i + args.k] for i in range(len(monomer))}
    kmers |= {x.translate(complement)[::-1] for x in kmers}

    total = satellite = non_n = used = 0
    k = args.k
    for i, (_name, seq) in enumerate(records(args.input)):
        if i % args.every:
            continue
        used += 1
        covered = bytearray(len(seq))
        for j in range(len(seq) - k + 1):
            if seq[j : j + k] in kmers:
                covered[j : j + k] = b"\x01" * k
        total += len(seq)
        satellite += sum(covered)
        non_n += len(seq) - seq.count("N")
        if args.max_reads and used >= args.max_reads:
            break
    percent = 100 * satellite / non_n if non_n else 0.0
    print(
        f"{args.input}: sequences used {used}, bases {total / 1e6:.1f} Mb (non-N {non_n / 1e6:.1f} Mb), "
        f"satellite {k}-mer coverage {satellite / 1e6:.2f} Mb = {percent:.2f}% of non-N bases"
    )


if __name__ == "__main__":
    main()
