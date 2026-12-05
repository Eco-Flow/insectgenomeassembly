"""One row per final chromosome: name, Hi-C group, length, telomere ends, unlocalized Mb, old chromosomes it comes from.
Also one row per old chromosome: where it went. Usage: python3 chrom_table.py report_bundle_dir species_prefix"""
import sys, csv, collections, re

B, SP = sys.argv[1], sys.argv[2]
def rows(p):
    with open(f"{B}/{p}") as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))

lay = rows("06e_curated/curated.layout.tsv")
names = {r["old"]: r["new"] for r in rows(f"07_final/{SP}_v2.names.tsv")}
# scaffold_N = line N of the layout
scaf_of = {f"scaffold_{r['line']}": r for r in lay}
chr_of_group, row_of_chr = {}, {}
for s, new in names.items():
    r = scaf_of.get(s)
    if r and r["role"] == "chrom":
        chr_of_group.setdefault(r["group"], []).append(new); row_of_chr[new] = r
unloc = collections.Counter()
for r in lay:
    if r["role"] == "unloc": unloc[r["group"]] += int(r["length"])
ch = {r["chromosome"]: r for r in rows("07_final/old_vs_new.chromosomes.tsv") if r["assembly"] == "new"}
old = {r["chromosome"]: r for r in rows("07_final/old_vs_new.chromosomes.tsv") if r["assembly"] == "old"}
o2n = rows("07_final/old_vs_new.old_to_new.tsv")
src = collections.defaultdict(list)
for r in o2n:
    for x in r["new_chromosomes_Mb"].split():
        c, mb = x.rsplit(":", 1); src[c].append((float(mb), r["old"]))
print("chr\tgroup\tMb\ttel_ends\tinternal\tsat_Mb\tunloc_Mb\tfrom_old\tlayout_note")
for new in sorted(row_of_chr, key=lambda c: int(re.sub(r"\D", "", c))):
    r = row_of_chr[new]; c = ch.get(new, {})
    s = sorted(src[new], reverse=True)
    print(f"{new}\t{r['group']}\t{int(r['length'])/1e6:.2f}\t{c.get('telomere_ends','?')}\t{c.get('internal_telomere_arrays','?')}\t"
          f"{int(c.get('satellite_bp', 0) or 0)/1e6:.2f}\t{unloc[r['group']]/1e6:.2f}\t"
          + " ".join(f"{o}:{mb:.2f}" for mb, o in s[:4]) + f"\t{r['note']}")
print()
print("old\tMb\ttel_ends\tinternal\tnew\tunloc\tunplaced\tnot_matched(sat)")
for r in o2n:
    o = old.get(r["old"].replace("old", "HiC_scaffold_"), {})
    print(f"{r['old']}\t{r['length_Mb']}\t{o.get('telomere_ends','?')}\t{o.get('internal_telomere_arrays','?')}\t{r['new_chromosomes_Mb']}\t"
          f"{r['unloc_Mb']}\t{r['unplaced_Mb']}\t{r['not_matched_Mb']}({r['of_which_satellite_Mb']})")
