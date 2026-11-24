"""Demo: alternative flow representations for the right-hand side of Figure 2C (sources version).

Each variant is the full 2C + source bars figure (183 mm wide) with a different way of showing where the 298.7M input cores
end up: PAZy + NR superfamilies or Logan superfamilies. Writes <variant>.svg and <variant>.png into this folder.

  v1_funnel          the fast-opening funnel (an earlier main-figure version)
  v2_sankey_source   bar end split by source; three bands (PAZy + NR -> PAZy + NR sf, Logan -> PAZy + NR sf, Logan -> Logan sf)
  v3_straight        straight-edged funnel, flat fills, the key flow labelled in the band
  v4_flowchart       box for all cores, count-scaled arrows into two superfamily boxes
  v5_alluvial        three stages: cores by source -> cores by superfamily kind -> superfamilies (count) by kind

Numbers: run2/input90/total.txt (input), data/cluster_stats.tsv, data/figure3_logan_adds.tsv. Same checks as the main builder.
"""
import csv, math, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
BASE = os.path.join(HERE, "..", "2c.hierarchical-clustering.svg")

# --- numbers ----------------------------------------------------------------------------------------------------------
IN_SRC = {"LG": 291_922_243, "NR": 6_764_617, "PL": 486}
tot = {}
with open(os.path.join(ROOT, "data", "cluster_stats.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        t = tot.setdefault(r["level"], {"LG": 0, "NR": 0, "PL": 0, "clusters": 0, "members": 0})
        for k in t: t[k] += int(r[k])
assert sum(IN_SRC.values()) == tot["L90"]["members"]
F3 = next(csv.DictReader(open(os.path.join(ROOT, "data", "figure3_logan_adds.tsv")), delimiter="\t"))
LG_IN_KN, LG_IN_LG = int(F3["logan_cores_in_existing"]), int(F3["logan_cores_in_logan_only"])
assert LG_IN_KN + LG_IN_LG == IN_SRC["LG"]
SF_KN = int(F3["superfamilies_pazy_nr"]); SF_LG = int(F3["logan_only_multi"]) + int(F3["logan_only_single"])
assert SF_KN + SF_LG == tot["L30"]["clusters"]
KN_CORES = IN_SRC["NR"] + IN_SRC["PL"]
N = sum(IN_SRC.values())
SFN = {"KN": KN_CORES + LG_IN_KN, "LG": LG_IN_LG}           # cores by superfamily kind
ROWS = [(26.65, IN_SRC)] + [(y, {k: tot[L][k] for k in IN_SRC}) for y, L in ((41.62, "L90"), (56.45, "L60"), (71.62, "L30"))]

# --- style --------------------------------------------------------------------------------------------------------------
INK, INK2 = "#5f3928", "#80543f"
COL = {"LG": "#679a79", "KN": "#9d5e91"}
NAME = {"LG": "Logan", "KN": "PAZy + NR"}
FONT = "font-family:'Ubuntu Sans',Helvetica,Arial,sans-serif"
FS, FS_S, FS_T = 2.3, 1.95, 1.7
W0, H0 = 88.975662, 99.303825
W1 = 183.0
X0, X1, BH = 86.0, 136.0, 5.0
XA, XS = 84.2, 81.0
LEVEL = [("circle", "#ac493d", "#e6bcb5"), ("hexagon", "#679a79", "#c1d6ca"),
         ("pentagon", "#9d5e91", "#d5b9d0"), ("square", "#cba945", "#e7d8aa")]
ST, SB = ROWS[0][0] - BH / 2, ROWS[-1][0] + BH / 2           # flow area spans the four bars vertically

def text(x, y, s, size=FS_S, fill=INK, anchor="start", weight="normal"):
    return (f'<text x="{x:.3f}" y="{y:.3f}" style="font-size:{size}px;{FONT};font-weight:{weight};fill:{fill};'
            f'text-anchor:{anchor};dominant-baseline:central">{s}</text>')

def rect(x, y, w, h, fill, extra=""):
    return f'<rect x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h:.3f}" style="fill:{fill};stroke:none{extra}" />'

def shape(kind, cx, cy, stroke, fill, r=1.45):
    st = f'style="fill:{fill};stroke:{stroke};stroke-width:0.35"'
    if kind == "circle": return f'<circle cx="{cx:.3f}" cy="{cy:.3f}" r="{r * 0.9:.3f}" {st} />'
    if kind == "square": s = r * 1.55; return f'<rect x="{cx - s / 2:.3f}" y="{cy - s / 2:.3f}" width="{s:.3f}" height="{s:.3f}" {st} />'
    k, a0 = {"hexagon": (6, 0.0), "pentagon": (5, -math.pi / 2)}[kind]
    pts = " ".join(f"{cx + r * math.cos(a0 + 2 * math.pi * i / k):.3f},{cy + r * math.sin(a0 + 2 * math.pi * i / k):.3f}" for i in range(k))
    return f'<polygon points="{pts}" {st} />'

def pct(x): return f"{x:.1f}%" if x >= 0.1 else f"{x:.2g}%"
def M(v): return f"{v / 1e6:.1f}M"

def grad(gid, xa, xb, c0, c1, o0=1.0, o1=0.6, vertical=False, ya=0.0, yb=0.0):
    xy = f'x1="0" y1="{ya:.3f}" x2="0" y2="{yb:.3f}"' if vertical else f'x1="{xa:.3f}" y1="0" x2="{xb:.3f}" y2="0"'
    return (f'<linearGradient id="{gid}" gradientUnits="userSpaceOnUse" {xy}>'
            f'<stop offset="0" style="stop-color:{c0};stop-opacity:{o0}" /><stop offset="1" style="stop-color:{c1};stop-opacity:{o1}" /></linearGradient>')

def band(xa, a1, b1, xb, a2, b2, fill, f1=0.5, f2=0.5, straight=False):
    """Band from [a1, b1] at xa to [a2, b2] at xb; f1, f2 place the Bezier control points as fractions of the run."""
    if straight:
        return f'<path d="M {xa:.3f} {a1:.3f} L {xb:.3f} {a2:.3f} L {xb:.3f} {b2:.3f} L {xa:.3f} {b1:.3f} Z" style="fill:{fill};stroke:none" />'
    c1, c2 = xa + f1 * (xb - xa), xa + f2 * (xb - xa)
    return (f'<path d="M {xa:.3f} {a1:.3f} C {c1:.3f} {a1:.3f} {c2:.3f} {a2:.3f} {xb:.3f} {a2:.3f} L {xb:.3f} {b2:.3f} '
            f'C {c2:.3f} {b2:.3f} {c1:.3f} {b1:.3f} {xa:.3f} {b1:.3f} Z" style="fill:{fill};stroke:none" />')

def base():
    """Source bars, y axis with level shapes, 0-100% scale (identical to the main figure)."""
    out = []
    for yc, c in ROWS:
        n = sum(c.values()); y = yc - BH / 2; w = X1 - X0; kn = c["NR"] + c["PL"]; wl = c["LG"] / n * w; wk = w - wl
        out += [f'<rect x="{X0:.3f}" y="{y:.3f}" width="{wk:.3f}" height="{BH}" style="fill:{COL["KN"]};stroke:#ffffff;stroke-width:0.25" />',
                f'<rect x="{X0 + wk:.3f}" y="{y:.3f}" width="{wl:.3f}" height="{BH}" style="fill:{COL["LG"]};stroke:#ffffff;stroke-width:0.25" />',
                text(X0, y - 1.4, pct(kn / n * 100), FS_S, COL["KN"], weight="bold"),
                text(X1, y - 1.4, pct(c["LG"] / n * 100), FS_S, COL["LG"], "end", "bold")]
        if yc == ROWS[0][0]:
            out += [text(X0, y + BH + 1.4, NAME["KN"], FS_S, COL["KN"], weight="bold"),
                    text(X1, y + BH + 1.4, NAME["LG"], FS_S, COL["LG"], "end", "bold")]
    out.append(f'<path d="M {XA} {ST - 0.5:.3f} V {SB + 0.5:.3f}" style="stroke:{INK2};stroke-width:0.25;fill:none" />')
    for (yc, _), (kind, sc, fc) in zip(ROWS, LEVEL):
        out += [f'<path d="M {XA - 0.8:.3f} {yc:.3f} H {XA}" style="stroke:{INK2};stroke-width:0.25" />', shape(kind, XS, yc, sc, fc)]
    ya = SB + 2.6
    out.append(f'<path d="M {X0} {ya} H {X1}" style="stroke:{INK2};stroke-width:0.25;fill:none" />')
    for p in (0, 25, 50, 75, 100):
        x = X0 + p / 100 * (X1 - X0)
        out += [f'<path d="M {x:.3f} {ya} V {ya + 0.8}" style="stroke:{INK2};stroke-width:0.25" />', text(x, ya + 2.2, f"{p}%", FS_S, INK2, "middle")]
    return out

def sf_labels(x, R):
    out = []
    for k in ("KN", "LG"):
        a, b = R[k]; ym = (a + b) / 2
        out += [text(x, ym - 2.3, NAME[k], FS_S, COL[k], weight="bold"), text(x, ym, "superfamilies", FS_S, COL[k], weight="bold"),
                text(x, ym + 2.3, f"{M(SFN[k])} · {SFN[k] / N * 100:.1f}%", FS_S, COL[k])]
    return out

def right_blocks(x, w, gap=0.8):
    sc = (SB - ST - gap) / N
    R = {"KN": [ST, ST + SFN["KN"] * sc]}; R["LG"] = [R["KN"][1] + gap, SB]
    return R, [rect(x, a, w, b - a, COL[k]) for k, (a, b) in R.items()]

# --- variants ------------------------------------------------------------------------------------------------------------
def v1_funnel():
    SX, SW, FG = 155.0, 3.2, 1.5
    R, blocks = right_blocks(SX, SW); xa, xb = X1, SX - FG
    Lb = {"KN": [ST, ST + SFN["KN"] / N * BH]}; Lb["LG"] = [Lb["KN"][1], ST + BH]
    out = [f'<defs>{grad("v1kn", xa, xb, COL["LG"], COL["KN"])}{grad("v1lg", xa, xb, COL["LG"], COL["LG"])}</defs>']
    out += [band(xa, *Lb[k], xb, *R[k], f"url(#v1{k.lower()})", 0.08, 0.30) for k in ("KN", "LG")]
    return out + blocks + [text(SX + SW / 2, ST - 1.4, "superfamily", FS_S, INK2, "middle")] + sf_labels(SX + SW + 1.2, R)

def v2_sankey_source():
    """Bar end split by source; PAZy + NR cores stay plum, Logan bands start green."""
    SX, SW, FG = 155.0, 3.2, 1.5
    R, blocks = right_blocks(SX, SW); xa, xb = X1 + 1.2, SX - FG
    # source column at the bar end (thin), PAZy + NR on top
    sh = BH / N; src = {"KN": [ST, ST + KN_CORES * sh]}; src["LG"] = [src["KN"][1], ST + BH]
    out = [rect(X1 + 0.3, a, 0.9, b - a, COL[k]) for k, (a, b) in src.items()]
    out.append(f'<defs>{grad("v2a", xa, xb, COL["LG"], COL["KN"])}{grad("v2b", xa, xb, COL["LG"], COL["LG"])}'
               f'{grad("v2c", xa, xb, COL["KN"], COL["KN"])}</defs>')
    sc = (SB - ST - 0.8) / N
    kn_r = R["KN"][0]
    flows = [("KN", src["KN"][0], KN_CORES, R["KN"][0], "url(#v2c)"),
             ("LG", src["LG"][0], LG_IN_KN, R["KN"][0] + KN_CORES * sc, "url(#v2a)"),
             ("LG", src["LG"][0] + LG_IN_KN * sh, LG_IN_LG, R["LG"][0], "url(#v2b)")]
    for _, y1, v, y2, fill in flows:
        out.append(band(xa, y1, y1 + v * sh, xb, y2, y2 + v * sc, fill, 0.15, 0.45))
    lx = xa + 0.62 * (xb - xa); ly = ST + 20.0                  # where the band is widest
    out.append(text(lx, ly, M(LG_IN_KN), FS_S, "#ffffff", "middle", "bold"))
    out.append(text(lx, ly + 2.3, "Logan cores", FS_T, "#ffffff", "middle", "bold"))
    return out + blocks + [text(SX + SW / 2, ST - 1.4, "superfamily", FS_S, INK2, "middle")] + sf_labels(SX + SW + 1.2, R)

def v3_straight():
    """Straight-edged funnel, flat translucent fills, the key flow labelled in the band."""
    SX, SW, FG = 155.0, 3.2, 1.5
    R, blocks = right_blocks(SX, SW); xa, xb = X1, SX - FG
    Lb = {"KN": [ST, ST + SFN["KN"] / N * BH]}; Lb["LG"] = [Lb["KN"][1], ST + BH]
    out = [band(xa, *Lb["KN"], xb, *R["KN"], COL["KN"], straight=True).replace(';stroke:none" />', ';stroke:none;fill-opacity:0.45" />'),
           band(xa, *Lb["LG"], xb, *R["LG"], COL["LG"], straight=True).replace(';stroke:none" />', ';stroke:none;fill-opacity:0.6" />')]
    out.append(text(xa + 0.55 * (xb - xa), ST + 9.0, f"{M(LG_IN_KN)} Logan", FS_T, INK, "middle", "bold"))
    out.append(text(xa + 0.55 * (xb - xa), ST + 11.2, f"+ {M(KN_CORES)} PAZy + NR", FS_T, INK, "middle", "bold"))
    return out + blocks + [text(SX + SW / 2, ST - 1.4, "superfamily", FS_S, INK2, "middle")] + sf_labels(SX + SW + 1.2, R)

def v4_flowchart():
    """All cores in a box beside the top bar; arrows (width ~ cores) down into two superfamily boxes."""
    bx0, bx1 = 139.0, 181.0
    out = [rect(bx0, ST, bx1 - bx0, BH, "#ffffff", f";stroke:{INK2};stroke-width:0.3"),
           text((bx0 + bx1) / 2, ST + BH / 2, f"all {M(N)} cores", FS_S, INK, "middle", "bold")]
    # target boxes
    ty0, ty1 = 52.0, SB
    L = (bx0, 159.0); Rb = (161.0, bx1)
    for (x0, x1), k in ((L, "KN"), (Rb, "LG")):
        out.append(rect(x0, ty0, x1 - x0, ty1 - ty0, COL[k], ";fill-opacity:1"))
        cx = (x0 + x1) / 2
        out += [text(cx, ty0 + 4.0, NAME[k], FS_S, "#ffffff", "middle", "bold"), text(cx, ty0 + 6.6, "superfamilies", FS_S, "#ffffff", "middle", "bold"),
                text(cx, ty0 + 11.0, M(SFN[k]), FS, "#ffffff", "middle", "bold"), text(cx, ty0 + 14.0, f"{SFN[k] / N * 100:.1f}% of cores", FS_T, "#ffffff", "middle")]
    out.append(text((L[0] + L[1]) / 2, ty1 - 4.4, f"{M(LG_IN_KN)} Logan", FS_T, "#ffffff", "middle"))
    out.append(text((L[0] + L[1]) / 2, ty1 - 2.3, f"+ {M(KN_CORES)} PAZy + NR", FS_T, "#ffffff", "middle"))
    out.append(text((Rb[0] + Rb[1]) / 2, ty1 - 4.4, "all Logan", FS_T, "#ffffff", "middle"))
    # arrows: width proportional to cores (max 16 mm), from the box bottom to each target top
    WMAX = 16.0; y0 = ST + BH + 0.6; y1 = ty0 - 2.2
    out.append(f'<defs>{grad("v4kn", 0, 0, COL["LG"], COL["KN"], 1, 1, True, y0, y1)}</defs>')
    for (x0, x1), k, fill in ((L, "KN", "url(#v4kn)"), (Rb, "LG", COL["LG"])):
        w = max(SFN[k] / N * WMAX, 1.2); xs = (bx0 + bx1) / 2 + (-w / 2 - 0.6 if k == "KN" else w / 2 + 0.6); xt = (x0 + x1) / 2
        out.append(f'<path d="M {xs - w / 2:.3f} {y0:.3f} C {xs - w / 2:.3f} {y0 + 9:.3f} {xt - w / 2:.3f} {y1 - 9:.3f} {xt - w / 2:.3f} {y1:.3f} '
                   f'L {xt + w / 2:.3f} {y1:.3f} C {xt + w / 2:.3f} {y1 - 9:.3f} {xs + w / 2:.3f} {y0 + 9:.3f} {xs + w / 2:.3f} {y0:.3f} Z" style="fill:{fill};stroke:none" />')
        ah = 1.9; out.append(f'<path d="M {xt - w / 2 - 1.2:.3f} {y1:.3f} L {xt + w / 2 + 1.2:.3f} {y1:.3f} L {xt:.3f} {y1 + ah:.3f} Z" style="fill:{COL[k]};stroke:none" />')
    return out

def v5_alluvial():
    """Three stages: cores by source -> cores by superfamily kind -> superfamilies (count) by kind."""
    xs = [139.0, 155.5, 172.0]; cw = 2.6; gap = 0.8
    H = SB - ST - gap
    def stack(sizes, total):
        y, pos = ST, {}
        for k in ("KN", "LG"): h = sizes[k] / total * H; pos[k] = [y, y + h]; y += h + gap
        return pos
    s1 = stack({"KN": KN_CORES, "LG": IN_SRC["LG"]}, N); s2 = stack(SFN, N); s3 = stack({"KN": SF_KN, "LG": SF_LG}, SF_KN + SF_LG)
    out = [f'<defs>{grad("v5a", xs[0] + cw, xs[1], COL["LG"], COL["KN"], 0.55, 0.55)}</defs>']
    sc = H / N
    # stage 1 -> 2 (cores conserved)
    out.append(band(xs[0] + cw, s1["KN"][0], s1["KN"][1], xs[1], s2["KN"][0], s2["KN"][0] + KN_CORES * sc, COL["KN"]).replace(';stroke:none', ';stroke:none;fill-opacity:0.55'))
    out.append(band(xs[0] + cw, s1["LG"][0], s1["LG"][0] + LG_IN_KN * sc, xs[1], s2["KN"][0] + KN_CORES * sc, s2["KN"][1], "url(#v5a)"))
    out.append(band(xs[0] + cw, s1["LG"][0] + LG_IN_KN * sc, s1["LG"][1], xs[1], *s2["LG"], COL["LG"]).replace(';stroke:none', ';stroke:none;fill-opacity:0.55'))
    # stage 2 -> 3 (cores -> superfamily counts: the same groups, rescaled)
    for k in ("KN", "LG"):
        out.append(band(xs[1] + cw, *s2[k], xs[2], *s3[k], COL[k]).replace(';stroke:none', ';stroke:none;fill-opacity:0.3'))
    for x, s in zip(xs, (s1, s2, s3)):
        out += [rect(x, a, cw, b - a, COL[k]) for k, (a, b) in s.items()]
    heads = [("cores", "by source"), ("cores", "by superfamily"), ("super-", "families")]
    for x, (h1, h2) in zip(xs, heads):
        out += [text(x + cw / 2, ST - 4.0, h1, FS_T, INK2, "middle"), text(x + cw / 2, ST - 1.9, h2, FS_T, INK2, "middle")]
    # numbers beside the blocks
    out += [text(xs[1] + cw + 0.8, (s2["KN"][0] + s2["KN"][1]) / 2, f"{SFN['KN'] / N * 100:.1f}%", FS_T, COL["KN"], weight="bold"),
            text(xs[1] + cw + 0.8, (s2["LG"][0] + s2["LG"][1]) / 2, f"{SFN['LG'] / N * 100:.1f}%", FS_T, COL["LG"], weight="bold"),
            text(xs[2] + cw + 0.8, (s3["KN"][0] + s3["KN"][1]) / 2 - 1.1, f"{SF_KN / 1e3:.1f}k", FS_T, COL["KN"], weight="bold"),
            text(xs[2] + cw + 0.8, (s3["KN"][0] + s3["KN"][1]) / 2 + 1.1, f"{SF_KN / (SF_KN + SF_LG) * 100:.1f}%", FS_T, COL["KN"]),
            text(xs[2] + cw + 0.8, (s3["LG"][0] + s3["LG"][1]) / 2 - 1.1, f"{SF_LG / 1e3:.1f}k", FS_T, COL["LG"], weight="bold"),
            text(xs[2] + cw + 0.8, (s3["LG"][0] + s3["LG"][1]) / 2 + 1.1, f"{SF_LG / (SF_KN + SF_LG) * 100:.1f}%", FS_T, COL["LG"])]
    return out

# --- write ---------------------------------------------------------------------------------------------------------------
def write(name, parts):
    svg = open(BASE).read()
    svg = svg.replace(f'width="{W0}mm"', f'width="{W1:.6f}mm"', 1).replace(f'viewBox="0 0 {W0} {H0}"', f'viewBox="0 0 {W1:.6f} {H0}"', 1)
    svg = svg.replace(f'<rect id="white-background" x="0" y="0" width="{W0}"', f'<rect id="white-background" x="0" y="0" width="{W1:.6f}"', 1)
    svg = re.sub(r'sodipodi:docname="[^"]*"', f'sodipodi:docname="{name}.svg"', svg, count=1)
    group = '<g id="source-breakdown">\n' + "\n".join(base() + parts) + "\n</g>"
    i = svg.rindex("</svg>"); svg = svg[:i] + group + "\n" + svg[i:]
    stem = os.path.join(HERE, name)
    open(stem + ".svg", "w").write(svg)
    import cairosvg
    cairosvg.svg2png(url=stem + ".svg", write_to=stem + ".png", output_width=int(W1 / 25.4 * 300))   # 300 dpi previews

if __name__ == "__main__":
    for fn in (v1_funnel, v2_sankey_source, v3_straight, v4_flowchart, v5_alluvial):
        write(fn.__name__, fn()); print("wrote", fn.__name__)
