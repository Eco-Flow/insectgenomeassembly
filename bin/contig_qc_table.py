#!/usr/bin/env python3
# Generated with the help of Claude (Anthropic).
"""Collect the QC of a sample's contig sets into one table, and choose the set to scaffold.

Reads, from --dir, the files named after each contig set (<sample>.<set>.*):
  <sample>.<set>.seqkit.tsv      seqkit stats --all --tabular
  <sample>.<set>.telomeres.txt   contig_telomeres.py summary line
  <sample>.<set>.satellite.txt   satellite_kmer_fraction.py (optional)
  short_summary*<sample>.<set>*.txt   BUSCO short summary (optional)
  *.qv, *.completeness.stats     Merqury assembly QV and k-mer completeness (optional)

Choice (--choose auto), in order: lowest duplicated BUSCO, then total size nearest the k-mer genome size
(--genome-size, from genome_size_from_hist.py), then highest Merqury QV. Criteria without data are skipped.
--choose <set> takes that set as it is.

Usage: contig_qc_table.py --sample ID --sets hap1,hap2,hic_primary,primary [--dir .] [--genome-size FILE]
                          [--reads-satellite FILE] [--choose auto|SET] [--chosen-out FILE] > table.tsv
"""

import argparse
import glob
import os
import re
import sys


def read(path):
    try:
        with open(path) as handle:
            return handle.read()
    except OSError:
        return ""


def merqury_rows(directory, suffix):
    """First column (assembly name) -> remaining columns, from every Merqury file with this suffix."""
    rows = {}
    for path in sorted(glob.glob(os.path.join(directory, f"*{suffix}"))):
        for line in read(path).splitlines():
            fields = line.rstrip("\n").split("\t")
            if len(fields) > 1:
                rows[fields[0]] = fields
    return rows


def merqury_value(rows, name, column):
    for key in (name, f"{name}.fasta", f"{name}.fa", f"{name}.fasta.gz", f"{name}.fa.gz"):
        if key in rows and len(rows[key]) > column:
            return rows[key][column]
    return "NA"


def number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--sample", required=True)
    parser.add_argument("--sets", required=True, help="comma-separated contig set names")
    parser.add_argument("--dir", default=".")
    parser.add_argument("--genome-size", help="genome_size_from_hist.py report")
    parser.add_argument("--reads-satellite", help="satellite_kmer_fraction.py report for the reads")
    parser.add_argument("--choose", default="auto")
    parser.add_argument("--chosen-out", help="write the chosen set name and the reason to this file")
    args = parser.parse_args()

    q = args.dir
    sets = [s for s in args.sets.split(",") if s]
    qv_rows = merqury_rows(q, ".qv")
    completeness_rows = merqury_rows(q, ".completeness.stats")

    kmer_mb = None
    if args.genome_size:
        match = re.search(r"genome size estimate[^:]*: ([\d.]+) Mb", read(args.genome_size))
        kmer_mb = float(match.group(1)) if match else None

    cols = [
        "assembly", "sequences", "total_Mb", "N50_Mb", "satellite_12mer_%", "ends_capped/ends", "T2T",
        "internal_telomere_arrays", "BUSCO", "Merqury_QV", "Merqury_completeness_%",
    ]
    print("\t".join(cols))
    metrics = {}
    for s in sets:
        base = os.path.join(q, f"{args.sample}.{s}")
        sk = read(f"{base}.seqkit.tsv").splitlines()
        seqs = tot = n50 = "NA"
        if len(sk) > 1:
            d = dict(zip(sk[0].split("\t"), sk[1].split("\t")))
            seqs = d.get("num_seqs", "NA")
            tot = f"{int(d['sum_len']) / 1e6:.1f}" if "sum_len" in d else "NA"
            n50 = f"{int(d['N50']) / 1e6:.2f}" if "N50" in d else "NA"
        sat = re.search(r"= ([\d.]+)%", read(f"{base}.satellite.txt"))
        sat = sat.group(1) if sat else "NA"
        t = read(f"{base}.telomeres.txt").rstrip("\n").split("\t")
        tel = dict(zip(t[1::2], t[2::2])) if len(t) > 2 else {}
        capped = f"{tel.get('ends_capped', 'NA')}/{tel.get('ends', 'NA')}"
        t2t = tel.get("T2T", "NA")
        internal = f"{tel.get('internal_arrays>=2kb', 'NA')} ({tel.get('internal_at_gap', 'NA').strip()} at gaps)"
        busco, dup = "NA", None
        summaries = glob.glob(os.path.join(q, f"short_summary*{args.sample}.{s}.txt")) or glob.glob(
            os.path.join(q, f"short_summary*{args.sample}.{s}*.txt")
        )
        if summaries:
            match = re.search(r"C:[\d.]+%\[S:[\d.]+%,D:([\d.]+)%\],F:[\d.]+%,M:[\d.]+%", read(summaries[0]))
            if match:
                busco, dup = match.group(0), float(match.group(1))
        name = f"{args.sample}.{s}"
        qv = merqury_value(qv_rows, name, 3)
        completeness = merqury_value(completeness_rows, name, 4)
        print("\t".join(map(str, [s, seqs, tot, n50, sat, capped, t2t, internal, busco, qv, completeness])))
        metrics[s] = {"dup": dup, "size": number(tot), "qv": number(qv)}

    reads_sat = re.search(r"= ([\d.]+)%", read(args.reads_satellite)) if args.reads_satellite else None
    print(f"\n# k-mer genome size: {kmer_mb if kmer_mb is not None else 'NA'} Mb")
    print(f"# satellite_12mer_% of the reads: {reads_sat.group(1) if reads_sat else 'NA'} (the target for every set)")
    print("# Merqury copy-number spectra (*.spectra-cn.*.png) show whether a set keeps both haplotypes of a region.")

    if args.choose != "auto":
        if args.choose not in sets:
            sys.exit(f"--choose {args.choose}: not one of the contig sets ({', '.join(sets)})")
        chosen, reason = args.choose, "chosen by the user"
    else:
        def key(s):
            m = metrics[s]
            return (
                m["dup"] if m["dup"] is not None else float("inf"),
                abs(m["size"] - kmer_mb) if (m["size"] is not None and kmer_mb is not None) else float("inf"),
                -m["qv"] if m["qv"] is not None else float("inf"),
            )

        chosen = sorted(sets, key=key)[0]
        m = metrics[chosen]
        reason = (
            "lowest duplicated BUSCO, then size nearest the k-mer genome size, then highest Merqury QV: "
            f"D {m['dup'] if m['dup'] is not None else 'NA'}%, "
            f"{m['size'] if m['size'] is not None else 'NA'} Mb against {kmer_mb if kmer_mb is not None else 'NA'} Mb, "
            f"QV {m['qv'] if m['qv'] is not None else 'NA'}"
        )
    print(f"# chosen for scaffolding: {chosen} ({reason})")
    if args.chosen_out:
        with open(args.chosen_out, "w") as handle:
            handle.write(f"{chosen}\t{reason}\n")


if __name__ == "__main__":
    main()
