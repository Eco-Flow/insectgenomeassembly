"""Fraction of bases covered by 12-mers of the 296-bp satellite monomer (both strands), for an assembly or for reads.
Run the same script on the assembly and on a sample of HiFi reads: because the metric is identical, the two
fractions are directly comparable (exact 12-mers miss diverged copies equally in both).
  reads fraction ~= assembly fraction -> the assembly represents the satellite in proportion (it is real at that level)
  reads fraction <  assembly fraction -> the assembly over-represents it (e.g. retained haplotigs)
  reads fraction >  assembly fraction -> arrays are collapsed; the genome holds even more satellite
Usage: python3 satellite_kmer_fraction.py satellite_296bp_consensus.fa input.fa|fq[.gz] [--every N] [--max-reads N]
  --every N : use every Nth read (reads only) to sample quickly
"""
import sys, gzip, argparse
ap = argparse.ArgumentParser(); ap.add_argument("satellite"); ap.add_argument("input")
ap.add_argument("--every", type=int, default=1); ap.add_argument("--max-reads", type=int, default=0)
ap.add_argument("--k", type=int, default=12)
a = ap.parse_args()
comp = str.maketrans("ACGTN", "TGCAN")
mono = "".join(l.strip() for l in open(a.satellite) if not l.startswith(">")).upper()
circ = mono + mono[:a.k - 1]
K = {circ[i:i + a.k] for i in range(len(mono))}; K |= {x.translate(comp)[::-1] for x in K}
def records(fn):
    op = gzip.open if fn.endswith(".gz") else open
    with op(fn, "rt") as fh:
        first = fh.readline()
        if first.startswith("@"):
            line = first
            while line:
                seq = fh.readline().strip(); fh.readline(); fh.readline()
                yield line[1:].split()[0], seq.upper(); line = fh.readline()
        else:
            name, buf = first[1:].split()[0], []
            for line in fh:
                if line.startswith(">"):
                    yield name, "".join(buf).upper(); name, buf = line[1:].split()[0], []
                else: buf.append(line.strip())
            yield name, "".join(buf).upper()
tot = sat = nonN = used = 0
for i, (name, s) in enumerate(records(a.input)):
    if i % a.every: continue
    used += 1
    cov = bytearray(len(s)); k = a.k
    for j in range(len(s) - k + 1):
        if s[j:j + k] in K: cov[j:j + k] = b"\x01" * k
    tot += len(s); sat += sum(cov); nonN += len(s) - s.count("N")
    if a.max_reads and used >= a.max_reads: break
print(f"{a.input}: sequences used {used}, bases {tot/1e6:.1f} Mb (non-N {nonN/1e6:.1f} Mb), "
      f"satellite 12-mer coverage {sat/1e6:.2f} Mb = {100*sat/nonN:.2f}% of non-N bases")
