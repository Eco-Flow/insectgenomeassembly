"""Collect the per-assembly QC files written by steps 3 and 7 into one table.
Usage: python3 qc_table.py <qc_dir>
"""
import sys, os, glob, re
q = sys.argv[1]
names = sorted({os.path.basename(p).split(".")[0] for p in glob.glob(f"{q}/*.seqkit.tsv")})
def read(p):
    try: return open(p).read()
    except OSError: return ""
cols = ["assembly", "sequences", "total_Mb", "N50_Mb", "satellite_12mer_%", "ends_capped/ends", "T2T", "internal_telomere_arrays",
        "BUSCO", "mito_contigs", "Merqury_QV", "Merqury_completeness_%"]
print("\t".join(cols))
for n in names:
    sk = read(f"{q}/{n}.seqkit.tsv").splitlines()
    seqs = tot = n50 = "NA"
    if len(sk) > 1:
        h, v = sk[0].split("\t"), sk[1].split("\t"); d = dict(zip(h, v))
        seqs = d.get("num_seqs", "NA"); tot = f"{int(d['sum_len'])/1e6:.1f}" if "sum_len" in d else "NA"
        n50 = f"{int(d['N50'])/1e6:.2f}" if "N50" in d else "NA"
    sat = re.search(r"= ([\d.]+)%", read(f"{q}/{n}.satellite.txt")); sat = sat.group(1) if sat else "NA"
    t = read(f"{q}/{n}.telomeres.txt").split("\t")
    tel = dict(zip(t[1::2], t[2::2])) if len(t) > 2 else {}
    capped = f"{tel.get('ends_capped','NA')}/{tel.get('ends','NA')}"; t2t = tel.get("T2T", "NA")
    internal = f"{tel.get('internal_arrays>=2kb','NA')} ({tel.get('internal_at_gap','NA').strip()} at gaps)"
    bs = glob.glob(f"{q}/busco/{n}/short_summary*.txt"); busco = "NA"
    if bs:
        m = re.search(r"C:[\d.]+%\[S:[\d.]+%,D:[\d.]+%\],F:[\d.]+%,M:[\d.]+%", read(bs[0])); busco = m.group(0) if m else "NA"
    mito = len([l for l in read(f"{q}/{n}.mito_contigs.txt").splitlines() if l.strip()]) if os.path.exists(f"{q}/{n}.mito_contigs.txt") else "NA"
    mq = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:] for l in read(f"{q}/merqury_summary.tsv").splitlines() if "\t" in l}
    qv, comp = (mq.get(n) or ["NA", "NA"])[:2]
    print("\t".join(map(str, [n, seqs, tot, n50, sat, capped, t2t, internal, busco, mito, qv, comp])))
print("\n# Merqury: see merqury/*/ for the QV of each set and the copy-number spectra (*.spectra-cn.*.png).")
print("# Target satellite_12mer_%: the HiFi-read value in 01_kmers/satellite_fraction_reads.txt (7.8% in Oct 2026 samples).")
