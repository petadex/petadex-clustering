"""Share of clusters per CATH domain at 90/60/30 % identity (100 % stacked bars)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

rows = [  # domain, c90, c60, c30 (30 % = Benjamin's unid/ recipe)
    ("α/β hydrolase", 14251247, 1366554, 32601),
    ("DD-peptidase/β-lactamase", 3652653, 303493, 6009),
    ("Cytochrome P450", 3499159, 266213, 8359),
    ("Amidase signature", 2612305, 120248, 2285),
    ("Peptidase S8/S53", 1859962, 317237, 6929),
    ("Metallo-phosphatases", 1162072, 89845, 1336),
    ("Trypsin-like", 961227, 257611, 13371),
    ("D-Ala esterase/amidase", 870239, 74365, 1261),
    ("Cupredoxins", 609273, 37535, 1745),
    ("SGNH hydrolase", 471927, 44703, 1000),
    ("Acid protease", 247635, 33842, 2007),
    ("Cytochrome c-like", 101061, 7431, 290),
    ("Oxygenase-like", 84313, 7250, 266),
    ("GH/deacetylase", 61852, 1771, 41),
    ("Peroxidase", 8576, 712, 24),
]
N_NAMED = 7  # fixed categorical palette has 8 slots; the rest fold into "Other"
# PETadex family-atlas CATH colours (vault: PETadex/PETadex.io/Rebuild-Aug-14/Color Palette.md).
# P450, S8/S53 and metallo-phosphatases have no atlas colour; they take the atlas colours of
# classes absent from this dataset (Arylesterase, Uridase-like, Cyclase-like).
palette = ["#4f8fe8",  # α/β hydrolase (atlas)
           "#2ecc71",  # DD-peptidase (atlas)
           "#f2c94c",  # Cytochrome P450 (atlas Arylesterase slot)
           "#e74c4c",  # Amidase (atlas)
           "#ec4899",  # Peptidase S8/S53 (atlas Uridase-like slot)
           "#a3e635",  # Metallo-phosphatases (atlas Cyclase-like slot)
           "#9b5be0"]  # Trypsin-like (atlas)
other_color = "#64748b"  # atlas "unclassified" slate
THEMES = {  # PETadex web semantic tokens
    "light": dict(bg="#ffffff", ink="#0f172a", muted="#64748b", border="#e2e8f0"),
    "dark": dict(bg="#0b1120", ink="#e8edf5", muted="#94a3b8", border="#26334a"),
}


def text_on(hex_color):
    r, g, b = (int(hex_color[i:i + 2], 16) / 255 for i in (1, 3, 5))
    lin = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in (r, g, b)]
    lum = 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]
    return "#0f172a" if lum > 0.2 else "#ffffff"

named = rows[:N_NAMED]
rest = rows[N_NAMED:]
labels = [r[0] for r in named] + [f"Other ({len(rest)} domains)"]
vals = np.array([r[1:] for r in named] + [np.sum([r[1:] for r in rest], axis=0)], dtype=float)
totals = vals.sum(axis=0)
share = vals / totals * 100
colors = palette + [other_color]
levels = ["90%", "60%", "30%"]
x = np.arange(3)



def render(name, t):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
    fig, ax = plt.subplots(figsize=(8.5, 7), facecolor=t["bg"])
    ax.set_facecolor(t["bg"])
    bottom = np.zeros(3)
    for lab, s, c in zip(labels, share, colors):
        ax.bar(x, s, bottom=bottom, width=0.55, color=c, edgecolor=t["bg"], linewidth=2, label=lab)
        for xi, si, b in zip(x, s, bottom):
            if si >= 3:
                ax.text(xi, b + si / 2, f"{si:.1f}%", ha="center", va="center", fontsize=8.5,
                        color=text_on(c))
        bottom += s

    ax.set_xticks(x, [f"{l} identity\n{int(n):,} clusters" for l, n in zip(levels, totals)], color=t["ink"])
    ax.set_ylim(0, 100)
    ax.set_ylabel("Share of clusters (%)", color=t["ink"])
    ax.invert_yaxis()  # largest domain (α/β hydrolase) on top, matching legend order
    ax.set_yticks([0, 25, 50, 75, 100], ["100", "75", "50", "25", "0"])
    for s in ("top", "right", "bottom"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(t["border"])
    ax.tick_params(axis="x", length=0)
    ax.tick_params(axis="y", colors=t["muted"])
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, labelcolor=t["ink"])
    ax.set_title("CATH domain composition of PETadex clusters", loc="left", color=t["ink"],
                 fontsize=13, pad=22)
    ax.text(0, 1.02, "Labels shown for segments ≥ 3%; 30% level from Benjamin's unid/ recipe",
            transform=ax.transAxes, color=t["muted"], fontsize=9)
    fig.tight_layout()
    out = "/watson/rnalab/dzhu/petadex-clustering/results/figures/domain_composition"
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{out}_{name}.{ext}", dpi=200, facecolor=t["bg"])
    plt.close(fig)


for name, t in THEMES.items():
    render(name, t)
for lab, s in zip(labels, share):
    print(f"{lab:28s}" + "  ".join(f"{v:5.1f}" for v in s))
