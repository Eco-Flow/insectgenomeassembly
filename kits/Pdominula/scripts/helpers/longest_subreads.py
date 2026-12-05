"""Reads for a CLR assembly from a PacBio subreads FASTQ: the longest subread of each ZMW, then the longest of those up to a
target number of bases, written as FASTA. Subreads of one ZMW are passes over the same molecule (consecutive in the file),
so keeping one per ZMW stops a molecule counting several times towards coverage. Two passes: lengths, then output.
Read names: movie/zmw/start_end (as in the Dovetail file), optionally after an SRA/ENA accession.
Usage: python3 longest_subreads.py subreads.fastq.gz out.fasta --target-bases 17600000000 [--min-len 1000]
"""
import sys, argparse, subprocess
ap = argparse.ArgumentParser(); ap.add_argument("fastq"); ap.add_argument("out")
ap.add_argument("--target-bases", type=int, required=True); ap.add_argument("--min-len", type=int, default=1000)
a = ap.parse_args()

def subread_name(header):   # movie/zmw/start_end
    for t in header[1:].split():
        if t.count("/") >= 2: return "/".join(t.split("/")[:3])
    sys.exit(f"no movie/zmw/start_end name in: {header.strip()}")

def n50(desc):   # lengths sorted longest first
    h, c = sum(desc) / 2, 0
    for L in desc:
        c += L
        if c >= h: return L
    return 0

def longest_per_zmw(fn):
    """yield (name, sequence) of the longest subread of each ZMW"""
    p = subprocess.Popen(["gzip", "-dc", fn] if fn.endswith(".gz") else ["cat", fn], stdout=subprocess.PIPE,
                         text=True, bufsize=1 << 20)
    cur = best = None
    while True:
        h = p.stdout.readline()
        if not h: break
        s = p.stdout.readline().rstrip("\n"); p.stdout.readline(); p.stdout.readline()
        name = subread_name(h); z = name.rsplit("/", 1)[0]
        if z != cur:
            if best: yield best
            cur, best = z, (name, s)
        elif len(s) > len(best[1]): best = (name, s)
    if best: yield best
    if p.wait() != 0: sys.exit(f"gzip failed on {fn}")

# pass 1: length cut-off that reaches the target
lens = sorted((len(s) for _, s in longest_per_zmw(a.fastq)), reverse=True)
tot, cut = 0, lens[-1]
for L in lens:
    tot += L; cut = L
    if tot >= a.target_bases: break
cut = max(cut, a.min_len)
print(f"ZMWs {len(lens)}; longest subread per ZMW: {sum(lens)/1e9:.2f} Gb, read N50 {n50(lens)} bp")

# pass 2: write the reads at or above the cut-off
kept = []
with open(a.out, "w") as out:
    for name, s in longest_per_zmw(a.fastq):
        if len(s) >= cut:
            out.write(f">{name}\n{s}\n"); kept.append(len(s))
kept.sort(reverse=True)
print(f"length cut-off {cut} bp; kept {len(kept)} reads, {sum(kept)/1e9:.2f} Gb "
      f"(target {a.target_bases/1e9:.2f} Gb), read N50 {n50(kept)} bp")
