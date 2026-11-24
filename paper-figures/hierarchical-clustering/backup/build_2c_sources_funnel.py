"""Figure 2C with a source breakdown: the 2C hierarchy plus, to the right of each level, a 100% bar of where its
members come from (Logan / PAZy + NR).

Protein row = the input cores; Enzyme / Family / Superfamily rows = the 90 / 60 / 30% cluster centroids, by source
(the same numbers as notebook figure 2, figures/fig2_source_of_centroids). Domain has no source split, so no bar.
On the far right, a Sankey funnel from the end of the top (Protein) bar follows all input cores to the kind of superfamily
they end up in (data/figure3_logan_adds.tsv). Total width 183 mm.

Reads 2c.hierarchical-clustering.svg (hand-drawn in Inkscape, left untouched) and data/cluster_stats.tsv + data/figure3_logan_adds.tsv.
Writes 2c.hierarchical-clustering.sources.funnel.svg (white), .transparent.svg and .png next to this script.
BACKUP (2026-11-06): the concave-funnel version, set aside when the bars-only version became the main figure.
Row centres (mm) were measured from a render of the base SVG; re-measure if 2C's layout changes.
"""
import csv, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
BASE = os.path.join(HERE, "..", "2c.hierarchical-clustering.svg")
STEM = os.path.join(HERE, "2c.hierarchical-clustering.sources.funnel")

# --- numbers ----------------------------------------------------------------------------------------------------------
IN_SRC = {"LG": 291_922_243, "NR": 6_764_617, "PL": 486}           # run2/input90/total.txt
tot = {}
with open(os.path.join(ROOT, "data", "cluster_stats.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        t = tot.setdefault(r["level"], {"LG": 0, "NR": 0, "PL": 0, "clusters": 0, "members": 0})
        for k in t: t[k] += int(r[k])
assert sum(IN_SRC.values()) == tot["L90"]["members"]
for L in ("L90", "L60", "L30"): assert tot[L]["LG"] + tot[L]["NR"] + tot[L]["PL"] == tot[L]["clusters"]
F3 = next(csv.DictReader(open(os.path.join(ROOT, "data", "figure3_logan_adds.tsv")), delimiter="\t"))
LG_IN_KN, LG_IN_LG = int(F3["logan_cores_in_existing"]), int(F3["logan_cores_in_logan_only"])
assert LG_IN_KN + LG_IN_LG == IN_SRC["LG"]
KN_CORES = IN_SRC["NR"] + IN_SRC["PL"]          # every PAZy / NR core is in a PAZy + NR superfamily by definition
FLOWS = [("KN", "KN", KN_CORES), ("LG", "KN", LG_IN_KN), ("LG", "LG", LG_IN_LG)]   # (core source, superfamily kind, cores)
ROWS = [  # (row centre y in mm, counts by source)
    (26.65, IN_SRC),
    (41.62, {k: tot["L90"][k] for k in IN_SRC}),
    (56.45, {k: tot["L60"][k] for k in IN_SRC}),
    (71.62, {k: tot["L30"][k] for k in IN_SRC}),
]

# --- style (figure 2) -------------------------------------------------------------------------------------------------
INK, INK2 = "#5f3928", "#80543f"
COL = {"LG": "#679a79", "KN": "#9d5e91"}               # Logan green, PAZy + NR plum (as in 2D)
NAME = {"LG": "Logan", "KN": "PAZy + NR"}
FONT = "font-family:'Ubuntu Sans',Helvetica,Arial,sans-serif"
FS, FS_S = 2.3, 1.95                                  # mm (about 6.5 pt and 5.5 pt)
EXTRA = 183.0 - 88.975662                             # mm added to the right: total width = 183 mm (double column)
X0, X1 = 86.0, 136.0                                  # bar span
SX1, SW = 155.0, 3.2                                  # Sankey: superfamily column x, column width
XA, XS = 84.2, 81.0                                   # y axis line, level-shape centres (tree art ends at 75.6 mm)
# level shapes and colours as drawn in 2C (stroke, fill)
LEVEL = [("circle", "#ac493d", "#e6bcb5"), ("hexagon", "#679a79", "#c1d6ca"),
         ("pentagon", "#9d5e91", "#d5b9d0"), ("square", "#cba945", "#e7d8aa")]
BH = 5.0                                              # bar height

def text(x, y, s, size=FS, fill=INK, anchor="start", weight="normal"):
    return (f'<text x="{x:.3f}" y="{y:.3f}" style="font-size:{size}px;{FONT};font-weight:{weight};fill:{fill};'
            f'text-anchor:{anchor};dominant-baseline:central">{s}</text>')

def shape(kind, cx, cy, stroke, fill, r=1.45):
    import math
    st = f'style="fill:{fill};stroke:{stroke};stroke-width:0.35"'
    if kind == "circle": return f'<circle cx="{cx:.3f}" cy="{cy:.3f}" r="{r * 0.9:.3f}" {st} />'
    if kind == "square": s = r * 1.55; return f'<rect x="{cx - s / 2:.3f}" y="{cy - s / 2:.3f}" width="{s:.3f}" height="{s:.3f}" {st} />'
    k, a0 = {"hexagon": (6, 0.0), "pentagon": (5, -math.pi / 2)}[kind]
    pts = " ".join(f"{cx + r * math.cos(a0 + 2 * math.pi * i / k):.3f},{cy + r * math.sin(a0 + 2 * math.pi * i / k):.3f}" for i in range(k))
    return f'<polygon points="{pts}" {st} />'

def pct(x):
    return f"{x:.1f}%" if x >= 0.1 else f"{x:.2g}%"

out = ['<g id="source-breakdown">']

for yc, c in ROWS:
    n = sum(c.values()); y = yc - BH / 2; w = X1 - X0
    kn = c["NR"] + c["PL"]; wl = c["LG"] / n * w
    wk = w - wl                                       # PAZy + NR on the left, Logan on the right
    out.append(f'<rect x="{X0:.3f}" y="{y:.3f}" width="{wk:.3f}" height="{BH}" style="fill:{COL["KN"]};stroke:#ffffff;stroke-width:0.25" />')
    out.append(f'<rect x="{X0 + wk:.3f}" y="{y:.3f}" width="{wl:.3f}" height="{BH}" style="fill:{COL["LG"]};stroke:#ffffff;stroke-width:0.25" />')
    # percentages above the bar, each over its own end, in its segment's colour (the key names the sources)
    out.append(text(X0, y - 1.4, pct(kn / n * 100), FS_S, COL["KN"], weight="bold"))
    out.append(text(X1, y - 1.4, pct(c["LG"] / n * 100), FS_S, COL["LG"], "end", "bold"))
    if yc == ROWS[0][0]:                              # top bar only: name the sources beneath it, same alignment
        out.append(text(X0, y + BH + 1.4, NAME["KN"], FS_S, COL["KN"], weight="bold"))
        out.append(text(X1, y + BH + 1.4, NAME["LG"], FS_S, COL["LG"], "end", "bold"))

# y axis: one tick per level, labelled with that level's 2C shape
out.append(f'<path d="M {XA} {ROWS[0][0] - BH / 2 - 0.5:.3f} V {ROWS[-1][0] + BH / 2 + 0.5:.3f}" style="stroke:{INK2};stroke-width:0.25;fill:none" />')
for (yc, _), (kind, sc, fc) in zip(ROWS, LEVEL):
    out.append(f'<path d="M {XA - 0.8:.3f} {yc:.3f} H {XA}" style="stroke:{INK2};stroke-width:0.25" />')
    out.append(shape(kind, XS, yc, sc, fc))

# Sankey funnel: from the right end of the top (Protein) bar, all input cores fan out to the kind of superfamily they end
# up in. The funnel leaves the bar green and the band into PAZy + NR superfamilies shades gradually to plum.
N = sum(IN_SRC.values()); GAP = 0.8; FOP = 0.6                 # gap between the right blocks, funnel opacity at the superfamily end
ST, SB = ROWS[0][0] - BH / 2, ROWS[-1][0] + BH / 2             # right column spans the four bars
sf_n = {"KN": KN_CORES + LG_IN_KN, "LG": LG_IN_LG}
assert sum(sf_n.values()) == N
sc_r = (SB - ST - GAP) / N; sc_l = BH / N                       # mm per core at the superfamily column / at the bar end
R = {"KN": [ST, ST + sf_n["KN"] * sc_r]}; R["LG"] = [R["KN"][1] + GAP, SB]
Lb = {"KN": [ST, ST + sf_n["KN"] * sc_l]}; Lb["LG"] = [Lb["KN"][1], ST + BH]
FGAP = 1.5                                                     # gap between the funnel's end and the superfamily blocks (mm)
xa, xb = X1, SX1 - FGAP
grad = lambda gid, c1: (f'<linearGradient id="{gid}" gradientUnits="userSpaceOnUse" x1="{xa:.3f}" y1="0" x2="{xb:.3f}" y2="0">'
                        f'<stop offset="0" style="stop-color:{COL["LG"]};stop-opacity:1" />'      # solid bar green at the bar end
                        f'<stop offset="1" style="stop-color:{c1};stop-opacity:{FOP}" /></linearGradient>')
out.append(f'<defs>{grad("funnel-kn", COL["KN"])}{grad("funnel-lg", COL["LG"])}</defs>')
# concave (horn-shaped) funnel: every edge is the parabola y = y_start + (y_end - y_start) * t^2 (quadratic Bezier with its
# control point at mid-run, level with the start), so it leaves the bar level and steepens toward the blocks. The PAZy + NR
# band keeps a flat top; the Logan band shares its upper edge with the PAZy + NR band's lower edge, so they sit flush.
xm = (xa + xb) / 2
for k, fill in (("KN", "url(#funnel-kn)"), ("LG", "url(#funnel-lg)")):
    (y1, y1b), (y2, y2b) = Lb[k], R[k]
    out.append(f'<path d="M {xa:.3f} {y1:.3f} Q {xm:.3f} {y1:.3f} {xb:.3f} {y2:.3f} L {xb:.3f} {y2b:.3f} '
               f'Q {xm:.3f} {y1b:.3f} {xa:.3f} {y1b:.3f} Z" style="fill:{fill};stroke:none" />')
for k, (a, b) in R.items():
    out.append(f'<rect x="{SX1:.3f}" y="{a:.3f}" width="{SW}" height="{b - a:.3f}" style="fill:{COL[k]};stroke:none" />')
out.append(text(SX1 + SW / 2, ST - 1.4, "superfamily", FS_S, INK2, "middle"))
# right-column labels: kind of superfamily, cores, share of all cores
for k, lab in (("KN", "PAZy + NR"), ("LG", "Logan")):
    a, b = R[k]; ym = (a + b) / 2; v = sf_n[k]
    out.append(text(SX1 + SW + 1.2, ym - 2.3, lab, FS_S, COL[k], weight="bold"))
    out.append(text(SX1 + SW + 1.2, ym, "superfamilies", FS_S, COL[k], weight="bold"))
    out.append(text(SX1 + SW + 1.2, ym + 2.3, f"{v / 1e6:.1f}M · {v / N * 100:.1f}%", FS_S, COL[k]))

# shared 0-100% scale under the superfamily bar
ya = ROWS[-1][0] + BH / 2 + 2.6
out.append(f'<path d="M {X0} {ya} H {X1}" style="stroke:{INK2};stroke-width:0.25;fill:none" />')
for p in (0, 25, 50, 75, 100):
    x = X0 + p / 100 * (X1 - X0)
    out.append(f'<path d="M {x:.3f} {ya} V {ya + 0.8}" style="stroke:{INK2};stroke-width:0.25" />')
    out.append(text(x, ya + 2.2, f"{p}%", FS_S, INK2, "middle"))
out.append("</g>")
group = "\n".join(out)

# --- splice into a copy of 2C -----------------------------------------------------------------------------------------
svg = open(BASE).read()
W0, H0 = 88.975662, 99.303825
W1 = W0 + EXTRA
svg = svg.replace(f'width="{W0}mm"', f'width="{W1:.6f}mm"', 1).replace(f'viewBox="0 0 {W0} {H0}"', f'viewBox="0 0 {W1:.6f} {H0}"', 1)
svg = svg.replace(f'<rect id="white-background" x="0" y="0" width="{W0}"', f'<rect id="white-background" x="0" y="0" width="{W1:.6f}"', 1)
assert f'{W1:.6f}' in svg and 'id="white-background"' in svg
svg = re.sub(r'sodipodi:docname="[^"]*"', 'sodipodi:docname="2c.hierarchical-clustering.sources.funnel.svg"', svg, count=1)
i = svg.rindex("</svg>"); svg = svg[:i] + group + "\n" + svg[i:]
open(STEM + ".svg", "w").write(svg)
open(STEM + ".transparent.svg", "w").write(re.sub(r'<rect id="white-background"[^>]*/>', "", svg, count=1))
try:
    import cairosvg
    cairosvg.svg2png(url=STEM + ".svg", write_to=STEM + ".png", output_width=int(W1 / 25.4 * 600))   # 600 dpi
except ImportError:
    print("cairosvg not installed: PNG not written")
for (yc, c), lab in zip(ROWS, ("protein", "enzyme 90", "family 60", "superfamily 30")):
    n = sum(c.values()); print(f"{lab:15s} n={n:>11,}  Logan {c['LG'] / n * 100:.4g}%  PAZy + NR {(c['NR'] + c['PL']) / n * 100:.4g}%")
