"""Clusters per CATH domain at 90/60/30 % identity (grouped horizontal bars, log scale)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, FuncFormatter
import numpy as np

rows = [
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
levels = ["90%", "60%", "30%"]
colors = ["#104281", "#2a78d6", "#86b6ef"]  # ordinal blue ramp, dark = finest level
ink, muted, grid = "#1f1f1e", "#6b6a66", "#e4e3df"

names = [r[0] for r in rows]
vals = np.array([r[1:] for r in rows], dtype=float)
n = len(rows)
h = 0.26
y = np.arange(n)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
fig, ax = plt.subplots(figsize=(9, 8.5))
for j, (lvl, c) in enumerate(zip(levels, colors)):
    ax.barh(y + (j - 1) * h, vals[:, j], height=h - 0.03, color=c, label=f"{lvl} identity",
            edgecolor="white", linewidth=0.8)
    for yi, v in zip(y, vals[:, j]):
        ax.text(v * 1.08, yi + (j - 1) * h, f"{int(v):,}", va="center", ha="left",
                fontsize=7, color=muted)

ax.set_xscale("log")
ax.set_xlim(10, 1e8)
ax.xaxis.set_major_locator(LogLocator(base=10))
ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v):,}"))
ax.set_yticks(y, names, color=ink)
ax.invert_yaxis()
ax.set_xlabel("Clusters (log scale)", color=ink)
ax.grid(axis="x", color=grid, linewidth=0.8)
ax.set_axisbelow(True)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.spines["bottom"].set_color(grid)
ax.tick_params(axis="y", length=0)
ax.tick_params(axis="x", colors=muted)
ax.legend(loc="lower right", frameon=False)
ax.set_title("PETadex catalytic-core clusters per CATH domain", loc="left", color=ink,
             fontsize=13, pad=18)
ax.text(0, 1.012, "Centroids at 90 / 60 / 30 % identity; 30 % from Benjamin's unid/ recipe",
        transform=ax.transAxes, color=muted, fontsize=9)
fig.tight_layout()
out = "/watson/rnalab/dzhu/petadex-clustering/results/figures/clusters_by_domain"
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{out}.{ext}", dpi=200)
