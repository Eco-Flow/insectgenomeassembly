"""Metro map of Eco-Flow/insectgenomeassembly, written as SVG: python3 metro_map.py metro_map.svg

Lines: PacBio HiFi reads (blue), Hi-C reads (orange), the assembly (green). Where the Hi-C contacts are used beside the
assembly (scaffolding and curation), the two lines run side by side and the stations on both are pills.
"""
import sys

HIFI, HIC, ASM, OPT = "#3F8FD2", "#E8853D", "#24B064", "#9E9E9E"
W, H = 2380, 760
WIDTH = 14                    # every line
Y_HIFI, Y_ASM, Y_HIC = 300, 400, 560
Y_PAR = Y_ASM + WIDTH         # the Hi-C line beside the assembly line, touching it
out = []


def add(s):
    out.append(s)


def line(points, colour, dashed=False, width=WIDTH):
    d = "M " + " L ".join(f"{x} {y}" for x, y in points)
    dash = ' stroke-dasharray="18 10"' if dashed else ""
    add(f'<path d="{d}" fill="none" stroke="{colour}" stroke-width="{width}" stroke-linecap="round" stroke-linejoin="round"{dash}/>')


def label(x, y, text, optional=False, below=False):
    colour = "#666" if optional else "#222"
    style = ' font-style="italic"' if optional else ""
    if below:
        add(f'<text transform="translate({x + 8},{y + 30}) rotate(40)" font-size="17" fill="{colour}"{style}>{text}</text>')
    else:
        add(f'<text transform="translate({x + 6},{y - 24}) rotate(-40)" font-size="17" fill="{colour}"{style}>{text}</text>')


def station(x, y, text, optional=False, below=False, big=False):
    r = 17 if big else 13
    stroke = "#666" if optional else "#222"
    dash = ' stroke-dasharray="5 3"' if optional else ""
    add(f'<circle cx="{x}" cy="{y}" r="{r}" fill="white" stroke="{stroke}" stroke-width="4"{dash}/>')
    label(x, y, text, optional, below)


def pill(x, text):
    """A station on both the assembly line and the Hi-C line beside it"""
    top, bottom = Y_ASM - 13, Y_PAR + 13
    add(f'<rect x="{x - 13}" y="{top}" width="26" height="{bottom - top}" rx="13" fill="white" stroke="#222" stroke-width="4"/>')
    label(x, Y_ASM, text)


def note(x, dy, text, anchor="middle"):
    add(f'<text x="{x}" y="{Y_ASM + dy}" font-size="15" fill="#555" text-anchor="{anchor}">{text}</text>')


add(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Helvetica, Arial, sans-serif">')
add(f'<rect width="{W}" height="{H}" fill="white"/>')
add('<text x="40" y="58" font-size="34" font-weight="bold" fill="#333">Eco-Flow/insectgenomeassembly</text>')
sections = [("1", "Reads and k-mers", 110, 560), ("2", "Contigs", 560, 960), ("3", "Hi-C scaffolding", 960, 1290),
            ("4", "Curation by rule", 1290, 1700), ("5", "Finalising", 1700, 2340)]
for n, title, x0, x1 in sections:
    add(f'<rect x="{x0 + 6}" y="95" width="{x1 - x0 - 12}" height="{H - 200}" rx="14" fill="#F5F5F5" stroke="#DDD"/>')
    add(f'<circle cx="{x0 + 34}" cy="128" r="18" fill="#333"/><text x="{x0 + 34}" y="135" font-size="20" fill="white" text-anchor="middle" font-weight="bold">{n}</text>')
    add(f'<text x="{x0 + 62}" y="136" font-size="22" fill="#333" font-weight="bold">{title}</text>')

# lines, drawn before the stations so the stations sit on top
line([(70, Y_HIFI), (600, Y_HIFI), (640, Y_ASM)], HIFI)                        # HiFi reads into hifiasm
line([(70, Y_HIC), (1010, Y_HIC), (1050, Y_PAR), (1630, Y_PAR)], HIC)            # Hi-C reads, then beside the assembly
line([(560, Y_HIC), (640, Y_ASM)], HIC)                                           # Hi-C reads into hifiasm, for phasing
line([(640, Y_ASM), (2280, Y_ASM)], ASM)
line([(700, Y_ASM), (740, Y_ASM - 70), (800, Y_ASM - 70), (840, Y_ASM)], OPT, dashed=True)   # purge_dups branch

# 1. reads and k-mers
station(160, Y_HIFI, "cat fastq")
station(250, Y_HIFI, "NanoPlot")
station(340, Y_HIFI, "meryl")
station(430, Y_HIFI, "GenomeScope2")
station(510, Y_HIFI, "genome size")
station(160, Y_HIC, "cat fastq", below=True)
station(250, Y_HIC, "FastQC", below=True)
add(f'<text x="160" y="{Y_HIFI + 50}" font-size="15" fill="#555" text-anchor="middle">joins a sample\'s files</text>')
# 2. contigs
station(640, Y_ASM, "hifiasm", big=True)
station(770, Y_ASM - 70, "purge_dups (2b)", optional=True)
station(870, Y_ASM, "contig QC")
station(935, Y_ASM, "pick contig set")
note(662, 46, "hap1, hap2, Hi-C primary, primary", anchor="start")
note(870, 76, "seqkit, BUSCO, Merqury, telomeres")
note(935, 102, "by rule, or --contig_set")
# 3. Hi-C scaffolding
pill(1050, "bwa-mem2")
pill(1120, "pairtools")
pill(1190, "YaHS")
pill(1250, "contact maps")
# 4. curation
pill(1340, "telomere and satellite tracks")
pill(1410, "Hi-C evidence")
pill(1480, "fusion check")
pill(1550, "layout by rule")
pill(1630, "curated map")
note(1480, 52, "+ other haplotype (auto)")
# 5. finalising
station(1750, Y_ASM, "layout applied")
station(1820, Y_ASM, "mitogenome out")
station(1890, Y_ASM, "names by size")
station(1960, Y_ASM, "rescue from hap2", optional=True)
station(2040, Y_ASM, "final QC")
station(2120, Y_ASM, "final map")
station(2280, Y_ASM, "MultiQC", big=True)
note(2040, 46, "BUSCO, Merqury, ideogram")
note(1960, 76, "when hap1 or hap2 is scaffolded")

# legend
ly = H - 70
items = [(HIFI, False, "PacBio HiFi reads"), (HIC, False, "Hi-C reads"), (ASM, False, "assembly"), (OPT, True, "optional branch")]
x = 60
for colour, dashed, text in items:
    dash = ' stroke-dasharray="14 8"' if dashed else ""
    add(f'<line x1="{x}" y1="{ly}" x2="{x + 60}" y2="{ly}" stroke="{colour}" stroke-width="{WIDTH}" stroke-linecap="round"{dash}/>')
    add(f'<text x="{x + 75}" y="{ly + 6}" font-size="18" fill="#333">{text}</text>')
    x += 290
add(f'<circle cx="{x + 10}" cy="{ly}" r="12" fill="white" stroke="#666" stroke-width="4" stroke-dasharray="5 3"/>')
add(f'<text x="{x + 32}" y="{ly + 6}" font-size="18" fill="#333">optional or conditional step</text>')
add("</svg>")
open(sys.argv[1], "w").write("\n".join(out) + "\n")
