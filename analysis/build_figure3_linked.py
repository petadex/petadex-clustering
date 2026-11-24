"""Draft: Figure 3 with B linked to A. Left bar = the 291.9M Logan cores by where they go (old panel B); right bar = the
65,769 superfamilies by kind (old panel A). Bands join each core segment to the superfamilies it ends up in.
Both bars are scaled to 100 %, so band ends match in share, not in units. Reads data/figure3_logan_adds.tsv. Writes figures/fig3_logan_adds_linked.{png,svg} (the paper copy is hand-edited; see the end of the file)."""
import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
INK, SUB = "#1F2933", "#5F6B76"; C_KN, C_LG, C_LG1 = "#9d5e91", "#679a79", "#c1d6ca"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK, "figure.facecolor": "white", "svg.fonttype": "none"})   # SVG keeps real, editable <text>
t = pd.read_csv(os.path.join(ROOT, "data", "figure3_logan_adds.tsv"), sep="\t").iloc[0]
known, multi, single, total = (int(t[k]) for k in ("superfamilies_pazy_nr", "logan_only_multi", "logan_only_single", "superfamilies_total"))
cores, joined, alone = (int(t[k]) for k in ("logan_cores", "logan_cores_in_existing", "logan_cores_in_logan_only"))
pj = joined / cores * 100; sk, sm = known / total * 100, multi / total * 100

fig, ax = plt.subplots(figsize=(7.2, 5.6)); fig.subplots_adjust(left=0.04, right=0.96, top=0.80, bottom=0.04)
XL, XR, W = 0.0, 2.2, 0.5                     # bar centres, bar width
def bar(x, y0, y1, c): ax.add_patch(plt.Rectangle((x - W / 2, y0), W, y1 - y0, color=c, ec="white", lw=1.2))
def band(a0, a1, b0, b1, c0, c1):
    """Band from the left bar (colour c0) to the right bar (colour c1), shading from one to the other."""
    xs = np.linspace(XL + W / 2, XR - W / 2, 200); s = (1 - np.cos(np.pi * (xs - xs[0]) / (xs[-1] - xs[0]))) / 2
    poly = ax.fill_between(xs, a0 + (b0 - a0) * s, a1 + (b1 - a1) * s, color="none", lw=0)
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("b", [c0, c1])
    im = ax.imshow(np.linspace(0, 1, 256)[None, :], cmap=cmap, alpha=0.38, aspect="auto",
                   extent=(xs[0], xs[-1], min(a0, b0), max(a1, b1)), interpolation="bicubic")
    im.set_clip_path(poly.get_paths()[0], transform=ax.transData)
    ax.plot(xs, a1 + (b1 - a1) * s, color="white", lw=1.6)        # white edge so neighbouring bands stay apart

bar(XL, 0, pj, C_LG); bar(XL, pj, 100, C_LG)          # all Logan cores: green, split by where they go
bar(XR, 0, sk, C_KN); bar(XR, sk, sk + sm, C_LG); bar(XR, sk + sm, 100, C_LG1)
band(0, pj, 0, sk, C_LG, C_KN); band(pj, 100, sk, 100, C_LG, C_LG)

kw = dict(fontsize=9.5, fontweight="bold")
ax.text(XL, pj / 2, f"{joined / 1e6:.1f}M\n({pj:.1f}%)", ha="center", va="center", color="white", **kw)
ax.text(XL - W / 2 - 0.08, (pj + 100) / 2, f"{alone / 1e6:.1f}M ({100 - pj:.1f}%)", ha="right", va="center", color=C_LG, **kw)
ax.text(XR, sk / 2, f"{known:,}\n({sk:.1f}%)", ha="center", va="center", color="white", **kw)
ax.text(XR, sk + sm / 2, f"{multi:,}\n({sm:.1f}%)", ha="center", va="center", color="white", **kw)
ax.text(XR, sk + sm + (100 - sk - sm) / 2, f"{single:,}\n({100 - sk - sm:.1f}%)", ha="center", va="center", color=INK, **kw)
for y, lab, c in [(sk / 2, "PAZy + NR\nsuperfamilies", C_KN), (sk + sm / 2, "Logan\nSuperfamily", C_LG),
                  (sk + sm + (100 - sk - sm) / 2, "Logan Superfamily-\nSingleton", "#7fa98d")]:
    ax.text(XR + W / 2 + 0.08, y, lab, ha="left", va="center", color=c, **kw)
ax.text((XL + XR) / 2, 7, "join a PAZy + NR\nsuperfamily", ha="center", va="center", color=C_KN, fontsize=9, fontweight="bold")
ax.text((XL + XR) / 2, 93, "form Logan\nsuperfamilies", ha="center", va="center", color=C_LG, fontsize=9, fontweight="bold")
for x, h, n in [(XL, "Logan cores", f"{cores / 1e6:.1f}M"), (XR, "Superfamilies", f"{total:,}")]:
    ax.text(x, 104, f"{h}\n{n}", ha="center", va="bottom", fontsize=10.5, fontweight="bold")
ax.set_xlim(-1.35, 3.45); ax.set_aspect("auto"); ax.set_ylim(-1, 112); ax.axis("off")
fig.text(0.04, 0.97, "What Logan adds to PETadex superfamilies", fontsize=13, fontweight="bold", va="top")
fig.text(0.04, 0.925, "90.3% of Logan cores join the 8.1k PAZy + NR superfamilies; the other 9.7% form 57.7k new ones (8.2×).\n"
         "Both bars are scaled to 100% (cores on the left, superfamilies on the right).", fontsize=8.6, color=SUB, va="top")
# Notebook copy only. paper-figures/logan-contribution/2d.logan-contribution.linked.svg was hand-edited in Inkscape
# (2026-11-06) and its PNG is rendered from that SVG, so this script must not write there.
for ext in ("png", "svg"): fig.savefig(os.path.join(ROOT, "figures", f"fig3_logan_adds_linked.{ext}"), dpi=300)
