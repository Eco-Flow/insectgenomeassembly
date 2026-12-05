"""Final names for the figures: a copy of curated.layout.tsv with chromosome lines renamed chrNN (step 7 names) and their
unlocalized pieces chrNN_unlocK, and a labels file 'chrNN -> chrNN · oldX' (the old chromosome giving most sequence).
Usage: prep_labels.py report_bundle species_prefix chrom_table.tsv out_dir"""
import sys, csv, os, collections
B, SP, CT, OUT = sys.argv[1:5]
names = {}
for r in csv.DictReader(open(f"{B}/07_final/{SP}_v2.names.tsv"), delimiter="\t"): names[r["old"]] = r["new"]
rows = list(csv.reader(open(f"{B}/06e_curated/curated.layout.tsv"), delimiter="\t"))
hdr, body = rows[0], rows[1:]
chr_of_group = collections.defaultdict(list)
for r in body:
    if r[2] == "chrom": chr_of_group[r[3]].append(names[f"scaffold_{r[0]}"])
k = collections.Counter()
with open(f"{OUT}/{SP}.layout.chr.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n"); w.writerow(hdr)
    for r in body:
        r = list(r)
        if r[2] == "chrom": r[1] = names[f"scaffold_{r[0]}"]
        elif r[2] == "unloc":
            # unlocalized pieces go with the group's (first, largest) chromosome
            c = sorted(chr_of_group[r[3]])[0]; k[c] += 1; r[1] = f"{c}_unloc{k[c]}"
        w.writerow(r)
with open(f"{OUT}/{SP}.labels.tsv", "w") as fh:
    for r in csv.DictReader((l for l in open(CT) if l.strip()), delimiter="\t"):
        if not r.get("chr", "").startswith("chr") or not r.get("from_old"): continue
        top = r["from_old"].split()[0].split(":")[0]
        fh.write(f"{r['chr']}\t{r['chr']} · {top}\n")
print("wrote", f"{OUT}/{SP}.layout.chr.tsv", f"{OUT}/{SP}.labels.tsv")
