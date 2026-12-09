# Generated with the help of Claude (Anthropic).
"""Metro map of Eco-Flow/insectgenomeassembly, written as SVG: python3 metro_map.py metro_map.svg

Lines carry data: PacBio HiFi reads (blue), the k-mer database made from them (purple), Hi-C reads (orange) and the
assembly (green). Where the Hi-C contacts are used beside the assembly, the two lines run side by side and the stations
on both are pills. Steps that run at the same time are drawn as a fan: the line splits into parallel tracks, one station
each, and joins again. Steps whose output only goes into the reports end a short spur. Input files stand at the
start of their line (or, if optional, beside the step they go into); the one setting drawn, the telomere repeat, is a
tag.
"""
import sys

HIFI, KMER, HIC, ASM, OPT = "#3F8FD2", "#8E6CC2", "#E8853D", "#24B064", "#9E9E9E"
W, H = 3580, 940
WIDTH = 14
Y_KMER, Y_HIFI, Y_ASM, Y_HIC = 215, 300, 480, 720
Y_PAR = Y_ASM + WIDTH            # the Hi-C line beside the assembly line, touching it
STEP = 48                        # spacing of the tracks of a fan
out = []


def add(s):
    out.append(s)


def line(points, colour, dashed=False):
    d = "M " + " L ".join(f"{x} {y}" for x, y in points)
    dash = ' stroke-dasharray="18 10"' if dashed else ""
    add(f'<path d="{d}" fill="none" stroke="{colour}" stroke-width="{WIDTH}" stroke-linecap="round" stroke-linejoin="round"{dash}/>')


def text(x, y, s, size=17, colour="#222", anchor="start", italic=False, rotate=None):
    style = ' font-style="italic"' if italic else ""
    if rotate is None:
        add(f'<text x="{x}" y="{y}" font-size="{size}" fill="{colour}" text-anchor="{anchor}"{style}>{s}</text>')
    else:
        add(f'<text transform="translate({x},{y}) rotate({rotate})" font-size="{size}" fill="{colour}"{style}>{s}</text>')


def station(x, y, label=None, optional=False, big=False, where="up"):
    r = 17 if big else 13
    stroke, dash = ("#666", ' stroke-dasharray="5 3"') if optional else ("#222", "")
    add(f'<circle cx="{x}" cy="{y}" r="{r}" fill="white" stroke="{stroke}" stroke-width="4"{dash}/>')
    colour = "#666" if optional else "#222"
    if label is None:
        return
    if where == "up":
        text(x + 6, y - 24, label, colour=colour, italic=optional, rotate=-40)
    elif where == "down":
        text(x + 8, y + 30, label, colour=colour, italic=optional, rotate=40)
    elif where == "right":
        text(x + 20, y - 12, label, colour=colour, italic=optional)


def pill(x, label, where="up"):
    """A station on both the assembly line and the Hi-C line beside it"""
    top, bottom = Y_ASM - 13, Y_PAR + 13
    add(f'<rect x="{x - 13}" y="{top}" width="26" height="{bottom - top}" rx="13" fill="white" stroke="#222" stroke-width="4"/>')
    if where == "up":
        text(x + 6, Y_ASM - 24, label, rotate=-40)
    else:
        text(x + 8, Y_PAR + 34, label, rotate=40)


def fan(x0, x1, tracks, colour=ASM, xs=None):
    """Steps that run at the same time: tracks at y offsets from the assembly line, split at x0 and joined at x1;
    tracks is a list of (offset, label, optional); the stations stand at xs"""
    xs = xs or x0 + 80
    for dy, label, optional in sorted(tracks, key=lambda t: not t[2]):   # optional tracks first, under the others
        if dy:
            line([(x0, Y_ASM), (x0 + 36, Y_ASM + dy), (x1 - 36, Y_ASM + dy), (x1, Y_ASM)], OPT if optional else colour, dashed=optional)
    for dy, label, optional in tracks:
        station(xs, Y_ASM + dy, label, optional=optional, where="right")


def file_icon(x, y, fmt, colour, optional=False):
    """An input file: a page with a folded corner, centred on (x, y), its format written on it"""
    w, h, f = 40, 52, 12
    x0, y0 = x - w / 2, y - h / 2
    dash = ' stroke-dasharray="5 3"' if optional else ""
    add(f'<path d="M {x0} {y0} h {w - f} l {f} {f} v {h - f} h {-w} z" fill="white" stroke="{colour}" stroke-width="3" stroke-linejoin="round"{dash}/>')
    add(f'<path d="M {x0 + w - f} {y0} v {f} h {f}" fill="none" stroke="{colour}" stroke-width="3" stroke-linejoin="round"/>')
    add(f'<text x="{x}" y="{y + 10}" font-size="12" font-weight="bold" fill="{colour}" text-anchor="middle">{fmt}</text>')


def setting(x, y, s):
    """A setting the user gives, as a tag centred on (x, y)"""
    w = 9 * len(s) + 20
    add(f'<rect x="{x - w / 2}" y="{y - 15}" width="{w}" height="30" rx="6" fill="white" stroke="#555" stroke-width="2.5"/>')
    add(f'<text x="{x}" y="{y + 5}" font-size="15" font-family="Menlo, Consolas, monospace" fill="#333" text-anchor="middle">{s}</text>')


def note(x, y, s, anchor="middle"):
    text(x, y, s, size=15, colour="#555", anchor=anchor)


add(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Helvetica, Arial, sans-serif">')
add(f'<rect width="{W}" height="{H}" fill="white"/>')
text(40, 58, "Eco-Flow/insectgenomeassembly", size=34, colour="#333")
sections = [("1", "Reads and k-mers", 110, 830), ("2", "Contigs", 830, 1450), ("3", "Hi-C scaffolding", 1450, 2010),
            ("4", "Curation by rule", 2010, 2740), ("5", "Finalising", 2740, 3520)]
for n, title, x0, x1 in sections:
    add(f'<rect x="{x0 + 6}" y="95" width="{x1 - x0 - 12}" height="{H - 200}" rx="14" fill="#F5F5F5" stroke="#DDD"/>')
    add(f'<circle cx="{x0 + 34}" cy="128" r="18" fill="#333"/><text x="{x0 + 34}" y="135" font-size="20" fill="white" text-anchor="middle" font-weight="bold">{n}</text>')
    text(x0 + 62, 136, title, size=22, colour="#333")

UP1, UP2, UP3 = Y_ASM - STEP - 30, Y_ASM - 2 * STEP - 30, Y_ASM - 3 * STEP - 50   # heights of side tracks and spurs

# --- lines (drawn first, so the stations sit on top) ---
# HiFi reads: joined, then to hifiasm; spur to NanoPlot; the k-mer branch leaves here too
line([(70, Y_HIFI), (840, Y_HIFI), (900, Y_ASM)], HIFI)
line([(210, Y_HIFI), (250, Y_HIFI + 60), (300, Y_HIFI + 60)], HIFI)
# the telomere repeat found at the read ends (optional, --telomere_motif auto), for hifiasm and the telomere steps
line([(560, Y_HIFI), (595, Y_HIFI + 60), (745, Y_HIFI + 60), (780, Y_HIFI)], OPT, dashed=True)
# k-mer database: meryl, genome size, then into the contig QC at Merqury; spur to GenomeScope2
line([(260, Y_HIFI), (300, Y_KMER), (1200, Y_KMER), (1200, Y_ASM - 2 * STEP)], KMER)
line([(420, Y_KMER), (455, Y_KMER - 55), (540, Y_KMER - 55)], KMER)
# Hi-C reads: joined; spur to FastQC; into hifiasm for phasing; beside the assembly from bwa-mem2 to the curated map
line([(70, Y_HIC), (1460, Y_HIC), (1500, Y_PAR), (2570, Y_PAR)], HIC)
line([(210, Y_HIC), (250, Y_HIC + 60), (300, Y_HIC + 60)], HIC)
line([(780, Y_HIC), (900, Y_ASM)], HIC)
# the assembly
line([(900, Y_ASM), (3460, Y_ASM)], ASM)
# purge_dups (optional) on the HiFi-only primary contigs
line([(950, Y_ASM), (985, Y_ASM - 2 * STEP), (1045, Y_ASM - 2 * STEP), (1080, Y_ASM)], OPT, dashed=True)
# report-only spur from the Hi-C evidence: the fusion check, its heatmaps, and the other haplotype (optional)
line([(2330, Y_ASM), (2365, UP2), (2540, UP2)], ASM)
line([(2400, UP2), (2430, UP3), (2470, UP3)], OPT, dashed=True)

# --- 1. reads and k-mers ---
station(160, Y_HIFI, "cat fastq")
station(300, Y_HIFI + 60, "NanoPlot", where="right")
note(130, Y_HIFI + 40, "joins a sample's files")
station(340, Y_KMER, "meryl")
station(540, Y_KMER - 55, "GenomeScope2", where="right")
station(720, Y_KMER, "genome size")
station(650, Y_HIFI + 60, "telomere repeat (auto)", optional=True, where="down")
station(160, Y_HIC, "cat fastq", where="down")
station(300, Y_HIC + 60, "FastQC", where="right")
# inputs: the reads (from the samplesheet) at the start of their lines; the telomere repeat, given or found, where it
# joins the HiFi line on its way to hifiasm and the telomere steps
file_icon(48, Y_HIFI, "fastq", HIFI)
text(48, Y_HIFI - 38, "HiFi", size=15, colour="#333", anchor="middle")
file_icon(42, Y_HIC - 6, "", HIC)
file_icon(52, Y_HIC + 4, "fastq", HIC)
text(48, Y_HIC + 52, "Hi-C R1, R2", size=15, colour="#333", anchor="middle")
add(f'<path d="M 830 {Y_HIFI - 35} V {Y_HIFI - 4}" stroke="#555" stroke-width="2.5"/>')
setting(830, Y_HIFI - 50, "--telomere_motif")

# --- 2. contigs ---
station(900, Y_ASM, "hifiasm", big=True)
note(925, Y_ASM + 46, "hap1, hap2,", anchor="start")
note(925, Y_ASM + 66, "Hi-C primary, primary", anchor="start")
station(1015, Y_ASM - 2 * STEP, "purge_dups (2b)", optional=True)
fan(1120, 1340, [(-2 * STEP, "Merqury", False), (-STEP, "BUSCO", False), (0, "seqkit", False), (STEP, "telomeres", False)], xs=1200)
note(1230, Y_ASM + 2 * STEP + 8, "on every contig set")
station(1390, Y_ASM, "pick contig set")
note(1370, Y_ASM + 2 * STEP + 32, "by rule, or --contig_set")

# --- 3. Hi-C scaffolding ---
pill(1500, "bwa-mem2")
pill(1580, "pairtools")
line([(1630, Y_ASM), (1665, UP1), (1890, UP1), (1925, Y_ASM)], ASM)
station(1710, UP1, "YaHS, contig correction", where="right")
pill(1710, "YaHS", where="down")
pill(1960, "contact maps")

# --- 4. curation ---
line([(2040, Y_ASM), (2075, UP1), (2205, UP1), (2240, Y_ASM)], ASM)
station(2110, UP1, "TRF satellites", where="right")
pill(2110, "telomere arrays", where="down")
pill(2290, "Hi-C evidence", where="down")
station(2400, UP2, "fusion check", where="right")
station(2540, UP2, "pair heatmaps", where="right")
station(2470, UP3, "other haplotype (auto)", optional=True, where="right")
pill(2420, "layout by rule", where="down")
line([(2470, Y_ASM), (2505, UP1), (2670, UP1), (2705, Y_ASM)], ASM)
station(2550, UP1, "unplaced copies", where="right")
pill(2550, "curated map", where="down")

# --- 5. finalising ---
station(2790, Y_ASM, "layout applied")
station(2860, Y_ASM, "mitogenome out")
station(2930, Y_ASM, "names by size")
station(3000, Y_ASM, "rescue from hap2", optional=True)
note(3060, Y_ASM + 44, "rescue: when hap1", anchor="end")
note(3060, Y_ASM + 64, "or hap2 is scaffolded", anchor="end")
add(f'<path d="M 2860 {Y_ASM + 16} V {Y_ASM + 124}" stroke="#888" stroke-width="2.5" stroke-dasharray="5 3"/>')
file_icon(2860, Y_ASM + 152, "fasta", "#888", optional=True)
text(2860, Y_ASM + 200, "--mito_fasta", size=14, colour="#555", anchor="middle")
# the final QC; the joined version (when there are unlocalized pieces); the telomeric HiFi reads mapped to the final
# assembly (optional, --telomere_reads)
fan(3120, 3445, [(-3 * STEP, "joined version", True), (-2 * STEP, "final map", False), (-STEP, "BUSCO", False), (0, "seqkit, telomeres", False),
                 (STEP, "Merqury", False), (2 * STEP, "ideogram", False), (3 * STEP, "telomere reads (auto)", True)], xs=3200)
station(3470, Y_ASM, "MultiQC", big=True)

# --- legend ---
ly = H - 70
items = [(HIFI, False, "PacBio HiFi reads"), (KMER, False, "k-mers of the HiFi reads"), (HIC, False, "Hi-C reads"),
         (ASM, False, "assembly"), (OPT, True, "optional branch")]
x = 60
for colour, dashed, label in items:
    dash = ' stroke-dasharray="14 8"' if dashed else ""
    add(f'<line x1="{x}" y1="{ly}" x2="{x + 60}" y2="{ly}" stroke="{colour}" stroke-width="{WIDTH}" stroke-linecap="round"{dash}/>')
    text(x + 75, ly + 6, label, size=18, colour="#333")
    x += 330
add(f'<circle cx="{x + 10}" cy="{ly}" r="12" fill="white" stroke="#666" stroke-width="4" stroke-dasharray="5 3"/>')
text(x + 32, ly + 6, "optional or conditional step", size=18, colour="#333")
file_icon(x + 330, ly, "", "#666")
text(x + 360, ly + 6, "input file", size=18, colour="#333")
setting(x + 560, ly, "--setting")
text(x + 625, ly + 6, "a setting the user gives", size=18, colour="#333")
text(60, ly + 44, "Stations stacked across a split line run at the same time. A short branch that ends in a station is a report: its results go to the output folders and MultiQC, not to the next step.", size=16, colour="#555")
add("</svg>")
open(sys.argv[1], "w").write("\n".join(out) + "\n")
