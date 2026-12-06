"""Metro map of Eco-Flow/insectgenomeassembly (SVG). Lines: HiFi reads, Hi-C reads, the assembly."""
import sys
HIFI, HIC, ASM, OPT = "#3F8FD2", "#E8853D", "#24B064", "#9E9E9E"
W, H = 2380, 760
Y_HIFI, Y_ASM, Y_HIC = 300, 400, 560
out = []
def add(s): out.append(s)
add(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Helvetica, Arial, sans-serif">')
add(f'<rect width="{W}" height="{H}" fill="white"/>')
add(f'<text x="40" y="58" font-size="34" font-weight="bold" fill="#333">Eco-Flow/insectgenomeassembly</text>')
# sections: (number, title, x0, x1)
sections = [("1", "Reads and k-mers", 110, 560), ("2", "Contigs", 560, 960), ("3", "Hi-C scaffolding", 960, 1290),
            ("4", "Curation by rule", 1290, 1700), ("5", "Finalising", 1700, 2340)]
for n, title, x0, x1 in sections:
    add(f'<rect x="{x0+6}" y="95" width="{x1-x0-12}" height="{H-200}" rx="14" fill="#F5F5F5" stroke="#DDD"/>')
    add(f'<circle cx="{x0+34}" cy="128" r="18" fill="#333"/><text x="{x0+34}" y="135" font-size="20" fill="white" text-anchor="middle" font-weight="bold">{n}</text>')
    add(f'<text x="{x0+62}" y="136" font-size="22" fill="#333" font-weight="bold">{title}</text>')
def line(points, colour, dashed=False, width=14):
    d = "M " + " L ".join(f"{x} {y}" for x, y in points)
    dash = ' stroke-dasharray="18 10"' if dashed else ''
    add(f'<path d="{d}" fill="none" stroke="{colour}" stroke-width="{width}" stroke-linecap="round" stroke-linejoin="round"{dash}/>')
# lines
line([(70, Y_HIFI), (600, Y_HIFI), (640, Y_ASM)], HIFI)
line([(70, Y_HIC), (1010, Y_HIC), (1050, Y_ASM + 20)], HIC)
line([(560, Y_HIC), (620, Y_ASM + 20)], HIC)                       # Hi-C phasing into hifiasm
line([(640, Y_ASM), (2280, Y_ASM)], ASM)
line([(1050, Y_ASM + 20), (1260, Y_ASM + 20)], HIC, width=8)          # Hi-C contacts alongside the assembly
line([(700, Y_ASM), (740, Y_ASM - 70), (800, Y_ASM - 70), (840, Y_ASM)], OPT, dashed=True, width=10)   # purge_dups branch
def station(x, y, label, optional=False, below=False, big=False):
    r = 17 if big else 13
    stroke = "#666" if optional else "#222"
    dash = ' stroke-dasharray="5 3"' if optional else ''
    add(f'<circle cx="{x}" cy="{y}" r="{r}" fill="white" stroke="{stroke}" stroke-width="4"{dash}/>')
    if below:
        add(f'<text transform="translate({x+8},{y+30}) rotate(40)" font-size="17" fill="#222">{label}</text>')
    else:
        add(f'<text transform="translate({x+6},{y-24}) rotate(-40)" font-size="17" fill="{"#666" if optional else "#222"}"{" font-style=\"italic\"" if optional else ""}>{label}</text>')
# 1. reads and k-mers
station(160, Y_HIFI, "merge runs")
station(250, Y_HIFI, "NanoPlot")
station(340, Y_HIFI, "meryl")
station(430, Y_HIFI, "GenomeScope2")
station(510, Y_HIFI, "genome size")
station(160, Y_HIC, "merge runs", below=True)
station(250, Y_HIC, "FastQC", below=True)
# 2. contigs
station(640, Y_ASM, "hifiasm", big=True)
station(770, Y_ASM - 70, "purge_dups (2b)", optional=True)
station(870, Y_ASM, "contig QC")
station(930, Y_ASM, "choose a set")
# 3. Hi-C scaffolding
station(1050, Y_ASM, "bwa-mem2", big=True)
station(1120, Y_ASM, "pairtools")
station(1190, Y_ASM, "YaHS")
station(1250, Y_ASM, "contact maps")
# 4. curation
station(1340, Y_ASM, "telomere and satellite tracks")
station(1410, Y_ASM, "Hi-C evidence")
station(1480, Y_ASM, "fusion check")
station(1550, Y_ASM, "layout by rule")
station(1630, Y_ASM, "curated map")
# 5. finalising
station(1750, Y_ASM, "layout applied")
station(1820, Y_ASM, "mitogenome out")
station(1890, Y_ASM, "names by size")
station(1960, Y_ASM, "rescue from hap2", optional=True)
station(2040, Y_ASM, "final QC")
station(2120, Y_ASM, "final map")
station(2280, Y_ASM, "MultiQC", big=True)
# small notes under stations
notes = [(662, 46, "start", "hap1, hap2, Hi-C primary, primary"), (900, 76, "middle", "seqkit, BUSCO, Merqury, telomeres"),
         (1480, 46, "middle", "+ other haplotype (auto)"), (2040, 46, "middle", "BUSCO, Merqury, ideogram"),
         (1960, 76, "middle", "when hap1 or hap2 is scaffolded")]
for x, dy, anchor, t in notes:
    add(f'<text x="{x}" y="{Y_ASM + dy}" font-size="15" fill="#555" text-anchor="{anchor}">{t}</text>')
# legend
ly = H - 70
items = [(HIFI, False, "PacBio HiFi reads"), (HIC, False, "Hi-C reads"), (ASM, False, "assembly"), (OPT, True, "optional branch")]
x = 60
for colour, dashed, label in items:
    dash = ' stroke-dasharray="14 8"' if dashed else ''
    add(f'<line x1="{x}" y1="{ly}" x2="{x+60}" y2="{ly}" stroke="{colour}" stroke-width="12" stroke-linecap="round"{dash}/>')
    add(f'<text x="{x+75}" y="{ly+6}" font-size="18" fill="#333">{label}</text>')
    x += 290
add(f'<circle cx="{x+10}" cy="{ly}" r="12" fill="white" stroke="#666" stroke-width="4" stroke-dasharray="5 3"/><text x="{x+32}" y="{ly+6}" font-size="18" fill="#333">optional or conditional step</text>')
add('</svg>')
open(sys.argv[1], "w").write("\n".join(out) + "\n")
