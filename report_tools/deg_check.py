"""Where the V2 genes and the DEGs went in the new assembly (Liftoff, step 8).
For every gene: unmapped, or its primary copy's place (chromosome / unlocalized / unplaced) and Liftoff's checks
(coverage, sequence identity, partial mapping, low identity, valid ORFs). DEGs = padj < 0.05 in the DESeq2 table.
Usage: deg_check.py lifted_genes.tsv.gz unmapped_features.txt res_table.tsv [--out genes.tsv]"""
import sys, gzip, csv, argparse, collections
ap = argparse.ArgumentParser(); ap.add_argument("lifted"); ap.add_argument("unmapped"); ap.add_argument("res")
ap.add_argument("--out"); a = ap.parse_args()

def place(seq):
    if seq.startswith("chr") and "_unloc" not in seq: return "chromosome"
    if "_unloc" in seq: return "unlocalized"
    return "unplaced"

genes, extra = {}, collections.Counter()
for l in gzip.open(a.lifted, "rt"):
    f = l.rstrip("\n").split("\t")
    if f[1] != "gene": continue
    at = dict(x.split("=", 1) for x in f[5].split(";") if "=" in x)
    if at.get("extra_copy_number", "0") != "0":
        extra[at["ID"]] += 1; continue
    genes[at["ID"]] = dict(seq=f[0], place=place(f[0]), cov=float(at.get("coverage", "nan")),
                           ident=float(at.get("sequence_ID", "nan")), orfs=at.get("valid_ORFs", "NA"),
                           partial="partial_mapping" in at, lowid="low_identity" in at)
unmapped = {l.strip() for l in open(a.unmapped) if l.strip()}

rows = list(csv.reader(open(a.res), delimiter="\t")); h = rows[0]; body = rows[1:]
off = 1 if len(body[0]) == len(h) + 1 else 0
pi = h.index("padj") + off; li = h.index("log2FoldChange") + off
degs = {r[0]: float(r[li]) for r in body if r[pi] not in ("NA", "") and float(r[pi]) < 0.05}
tested = {r[0] for r in body}

def tally(ids):
    t = collections.Counter()
    for g in ids:
        if g in genes:
            x = genes[g]; t[x["place"]] += 1
            if x["partial"] or x["lowid"] or x["cov"] < 0.9 or x["ident"] < 0.9: t["flagged"] += 1
            if x["orfs"] == "0": t["no_valid_ORF"] += 1
        elif g in unmapped: t["unmapped"] += 1
        else: t["missing_from_both"] += 1
    return t
allids = set(genes) | unmapped
print(f"V2 genes: {len(allids)}; lifted (primary copy) {len(genes)}; unmapped {len(unmapped)}; extra copies {sum(extra.values())} of {len(extra)} genes")
for name, ids in (("all genes", allids), ("genes in the DESeq2 table", tested), ("DEGs (padj < 0.05)", set(degs))):
    t = tally(ids)
    print(f"{name}: n={len(ids)}  " + "  ".join(f"{k}={t[k]}" for k in ("chromosome", "unlocalized", "unplaced", "unmapped", "flagged", "no_valid_ORF", "missing_from_both")))
lost = sorted(g for g in degs if g in unmapped)
print("DEGs unmapped:", " ".join(f"{g}({'queen' if degs[g] > 0 else 'worker'})" for g in lost) or "none")
up = sorted(g for g in degs if genes.get(g, {}).get("place") == "unplaced")
print("DEGs on unplaced pieces:", " ".join(f"{g}:{genes[g]['seq']}" for g in up) or "none")
fl = sorted(g for g in degs if g in genes and (genes[g]["partial"] or genes[g]["lowid"] or genes[g]["cov"] < 0.9 or genes[g]["ident"] < 0.9))
print("DEGs flagged (coverage or identity < 0.9):", " ".join(f"{g}(cov {genes[g]['cov']:.2f}, id {genes[g]['ident']:.2f})" for g in fl) or "none")
if a.out:
    with open(a.out, "w") as fh:
        fh.write("gene\tstatus\tsequence\tcoverage\tidentity\tvalid_ORFs\textra_copies\tDEG\tlog2FC\n")
        for g in sorted(allids):
            x = genes.get(g)
            st = x["place"] if x else "unmapped"
            fh.write(f"{g}\t{st}\t{x['seq'] if x else ''}\t{x['cov'] if x else ''}\t{x['ident'] if x else ''}\t{x['orfs'] if x else ''}\t{extra[g]}\t{'yes' if g in degs else ''}\t{degs.get(g, '')}\n")
