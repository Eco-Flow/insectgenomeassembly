"""Small-multiple histograms of minor-allele fractions (step 3b) as inline SVG for a report page, plus a summary table.
Bars: share of variable sites with minor-allele fraction >= 0.075 (below that is the sequencing-noise floor), one panel per
sample, one shared y scale. Colours come from the page's CSS variables (--sat bars, --muted text, --rule grid).
Usage: allele_fraction_panels.py "Title|sample note|allele_fractions.txt" [...] > snippet.html"""
import sys, html

def read(p):
    bins = []
    for l in open(p):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 2 and "-" in f[0] and f[0][0].isdigit():
            lo, hi = map(float, f[0].split("-")); bins.append((lo, hi, int(f[1])))
    head = open(p).readline().strip()
    return [b for b in bins if b[0] >= 0.075 - 1e-9], head

panels = []
for arg in sys.argv[1:]:
    title, note, path = arg.split("|")
    bins, head = read(path)
    tot = sum(n for _, _, n in bins)
    panels.append((title, note, bins, tot, head))
ymax = max(n / t for _, _, b, t, _ in panels for _, _, n in b)
ymax = 0.25 if ymax <= 0.25 else ymax * 1.1

W, H, L, R, T, B = 240, 156, 30, 8, 14, 30
pw, ph = W - L - R, H - T - B
x = lambda f: L + (f - 0.075) / (0.5 - 0.075) * pw
y = lambda v: T + ph - v / ymax * ph
out = ['<div class="afgrid">']
for title, note, bins, tot, head in panels:
    near = sum(n for lo, hi, n in bins if lo >= 0.45 - 1e-9)
    mid = sum(n for lo, hi, n in bins if 0.25 - 1e-9 <= lo < 0.30 - 1e-9)
    s = [f'<figure class="afpanel"><figcaption><strong>{title}</strong><br>{note}</figcaption>',
         f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{html.escape(title)}: minor-allele fractions of {tot:,} variable sites; '
         f'sites at 0.45-0.5 are {near / mid:.1f} times those at 0.25-0.3">']
    # band where one diploid wasp has most of its sites
    s.append(f'<rect x="{x(0.35):.1f}" y="{T}" width="{x(0.5) - x(0.35):.1f}" height="{ph}" class="afband"/>')
    for v in (0.1, 0.2):
        if v < ymax:
            s.append(f'<line x1="{L}" x2="{W - R}" y1="{y(v):.1f}" y2="{y(v):.1f}" class="afgrid-l"/>'
                     f'<text x="{L - 4}" y="{y(v) + 3:.1f}" text-anchor="end" class="aft">{int(v * 100)}%</text>')
    for lo, hi, n in bins:
        share = n / tot; bx = x(lo) + 0.8; bw = x(hi) - x(lo) - 1.6
        tip = f"{lo:.3f}-{hi:.3f}: {share * 100:.1f}% of variable sites ({n:,})"
        s.append(f'<g><title>{tip}</title><rect x="{x(lo):.1f}" y="{T}" width="{x(hi) - x(lo):.1f}" height="{ph}" fill="transparent"/>'
                 f'<rect x="{bx:.1f}" y="{y(share):.1f}" width="{bw:.1f}" height="{T + ph - y(share):.1f}" rx="1.5" class="afbar"/></g>')
    s.append(f'<line x1="{L}" x2="{W - R}" y1="{T + ph}" y2="{T + ph}" class="afaxis"/>')
    for v in (0.1, 0.25, 0.5):
        s.append(f'<text x="{x(v):.1f}" y="{T + ph + 12}" text-anchor="middle" class="aft">{v:g}</text>')
    s.append(f'<text x="{L + pw / 2:.1f}" y="{H - 3}" text-anchor="middle" class="aft">minor-allele fraction</text>')
    s.append('</svg></figure>')
    out.append("".join(s))
    print(f"{title}: variable sites >= 0.075: {tot:,}; 0.45-0.5 / 0.25-0.3 = {near / mid:.2f}", file=sys.stderr)
out.append('</div>')
print("\n".join(out))
