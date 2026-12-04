"""Four candidate figures: singleton vs non-singleton clusters, v2 Run 1 / Run 2 vs v1.1 (Benjamin)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.ticker import FuncFormatter
import numpy as np

LEVELS = ["90%", "60%", "30%"]
# run -> {level: (total clusters, singletons)}; Run 2 only re-did the 30 % level
RUNS = {
    "v2 Run 1": {"90%": (30453501, 15564260), "60%": (2928810, 1019461), "30%": (167232, 56050)},
    "v2 Run 2": {"30%": (77524, 18348)},
    "v1.1 (Benjamin)": {"90%": (18172960, 9169319), "60%": (1814296, 571803), "30%": (22235, 2940)},
}
# PETadex canonical 3-colour data-viz set (vault: Rebuild-Aug-14/Color Palette.md)
COL = {"v2 Run 1": "#2e86ab", "v2 Run 2": "#a23b72", "v1.1 (Benjamin)": "#f18f01"}
T = dict(bg="#ffffff", ink="#0f172a", muted="#64748b", border="#e2e8f0")
OUT = "/watson/rnalab/dzhu/petadex-clustering/results/figures/singleton_options"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": T["ink"],
                     "axes.labelcolor": T["ink"], "xtick.color": T["muted"], "ytick.color": T["muted"]})
comma = FuncFormatter(lambda v, _: f"{int(v):,}")


def tint(c, a=0.35):
    r, g, b = to_rgb(c)
    return (1 - a * (1 - r) - (1 - a) * 0, 1 - a * (1 - g), 1 - a * (1 - b)) if False else \
        tuple(1 - a * (1 - x) for x in (r, g, b))


def style(ax, grid_axis="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(T["border"])
    ax.grid(axis=grid_axis, color=T["border"], linewidth=0.8)
    ax.set_axisbelow(True)


def title(fig, main, sub):
    fig.suptitle(main, x=0.02, ha="left", y=0.985, fontsize=13, color=T["ink"])
    fig.text(0.02, 0.925, sub, ha="left", fontsize=9, color=T["muted"])


def save(fig, name):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{OUT}/{name}.{ext}", dpi=200, facecolor=T["bg"])
    plt.close(fig)


# ---- A: small multiples, one panel per level, stacked non-singleton (solid) + singleton (light) ----
fig, axes = plt.subplots(1, 3, figsize=(11, 5), facecolor=T["bg"])
for ax, lvl in zip(axes, LEVELS):
    runs = [r for r in RUNS if lvl in RUNS[r]]
    for i, r in enumerate(runs):
        tot, sing = RUNS[r][lvl]
        ax.bar(i, tot - sing, width=0.6, color=COL[r], edgecolor=T["bg"], linewidth=2)
        ax.bar(i, sing, bottom=tot - sing, width=0.6, color=tint(COL[r]), edgecolor=T["bg"], linewidth=2)
        ax.text(i, tot * 1.01, f"{sing / tot:.1%}\nsingletons", ha="center", va="bottom", fontsize=8,
                color=T["muted"])
    ax.set_xticks(range(len(runs)), [r.replace(" (", "\n(") for r in runs], color=T["ink"])
    ax.set_title(f"{lvl} identity", color=T["ink"], loc="left")
    ax.yaxis.set_major_formatter(comma)
    ax.set_ylim(0, max(RUNS[r][lvl][0] for r in runs) * 1.18)
    ax.tick_params(axis="x", length=0)
    style(ax)
axes[0].set_ylabel("Clusters")
from matplotlib.patches import Patch
fig.legend(handles=[Patch(color="#94a3b8", label="Non-singleton (solid)"),
                    Patch(color=tint("#94a3b8"), label="Singleton (light)")],
           loc="upper right", frameon=False, ncol=2, bbox_to_anchor=(0.99, 0.97))
title(fig, "A · Clusters per level, singletons stacked on top",
      "Each panel on its own linear scale; label = singleton share")
fig.tight_layout(rect=(0, 0, 1, 0.9))
save(fig, "A_small_multiples_stacked")

# ---- B: singleton share (%) by level, slope/dot chart ----
fig, ax = plt.subplots(figsize=(7.5, 5.5), facecolor=T["bg"])
xs = np.arange(3)
for r, d in RUNS.items():
    pts = [(i, d[l][1] / d[l][0] * 100) for i, l in enumerate(LEVELS) if l in d]
    px, py = zip(*pts)
    ax.plot(px, py, color=COL[r], linewidth=2, marker="o", markersize=9,
            markeredgecolor=T["bg"], markeredgewidth=2, zorder=3)
    ax.annotate(r, (px[-1], py[-1]), xytext=(12, 0), textcoords="offset points", va="center",
                color=T["ink"], fontsize=9)
    for x, y in pts:
        below = r.startswith("v1.1")
        ax.annotate(f"{y:.1f}%", (x, y), xytext=(0, -16 if below else 10), textcoords="offset points",
                    ha="center", fontsize=8, color=T["muted"])
ax.set_xticks(xs, [f"{l} identity" for l in LEVELS], color=T["ink"])
ax.set_xlim(-0.3, 2.9)
ax.set_ylim(0, 60)
ax.set_ylabel("Singleton clusters (% of clusters)")
ax.tick_params(axis="x", length=0)
style(ax)
title(fig, "B · Singleton share falls with identity — slower in v2",
      "Share of clusters that hold a single domain")
fig.tight_layout(rect=(0, 0, 1, 0.9))
save(fig, "B_singleton_share_slope")

# ---- C: grouped bars, total vs without singletons, log scale, all levels on one axis ----
fig, ax = plt.subplots(figsize=(10, 5.5), facecolor=T["bg"])
w = 0.26
order = list(RUNS)
for li, lvl in enumerate(LEVELS):
    for ri, r in enumerate(order):
        if lvl not in RUNS[r]:
            continue
        tot, sing = RUNS[r][lvl]
        x = li + (ri - 1) * w
        ax.bar(x, tot, width=w - 0.03, color=tint(COL[r]), edgecolor=T["bg"], linewidth=1.5)
        ax.bar(x, tot - sing, width=w - 0.03, color=COL[r], edgecolor=T["bg"], linewidth=1.5,
               label=r if li == 2 else None)
        ax.text(x, tot * 1.12, f"{tot - sing:,}", ha="center", va="bottom", fontsize=7,
                color=T["ink"], rotation=90)
ax.set_yscale("log")
ax.set_ylim(1e3, 2e8)
ax.yaxis.set_major_formatter(comma)
ax.set_xticks(range(3), [f"{l} identity" for l in LEVELS], color=T["ink"])
ax.tick_params(axis="x", length=0)
ax.set_ylabel("Clusters (log scale)")
h, l = ax.get_legend_handles_labels()
h += [Patch(color=tint("#94a3b8"))]
l += ["Singletons (light cap)"]
ax.legend(h, l, frameon=False, loc="upper right", ncol=2)
style(ax)
title(fig, "C · Clusters with and without singletons",
      "Solid = non-singleton clusters (labelled); light cap = singletons; log scale")
fig.tight_layout(rect=(0, 0, 1, 0.9))
save(fig, "C_grouped_log")

# ---- D: fold-change vs Benjamin, total vs non-singleton ----
fig, ax = plt.subplots(figsize=(8.5, 5.5), facecolor=T["bg"])
cases = [("v2 Run 1", "90%"), ("v2 Run 1", "60%"), ("v2 Run 1", "30%"), ("v2 Run 2", "30%")]
y = np.arange(len(cases))[::-1]
for yi, (r, lvl) in zip(y, cases):
    bt, bs = RUNS["v1.1 (Benjamin)"][lvl]
    t_, s_ = RUNS[r][lvl]
    f_all, f_ns = t_ / bt, (t_ - s_) / (bt - bs)
    ax.plot([f_ns, f_all], [yi, yi], color=T["border"], linewidth=3, zorder=1)
    ax.scatter(f_all, yi, s=90, color=tint(COL[r]), edgecolor=COL[r], linewidth=1.5, zorder=3)
    ax.scatter(f_ns, yi, s=90, color=COL[r], edgecolor=T["bg"], linewidth=2, zorder=3)
    if abs(f_all - f_ns) < 0.15:
        ax.annotate(f"{f_ns:.2f}× / {f_all:.2f}×", (f_all, yi), xytext=(12, 0),
                    textcoords="offset points", va="center", fontsize=9, color=T["ink"])
    else:
        ax.annotate(f"{f_all:.1f}×", (f_all, yi), xytext=(10, 0), textcoords="offset points",
                    va="center", fontsize=9, color=T["muted"])
        ax.annotate(f"{f_ns:.1f}×", (f_ns, yi), xytext=(-10, 0), textcoords="offset points",
                    va="center", ha="right", fontsize=9, color=T["ink"])
ax.axvline(1, color=T["muted"], linewidth=1, linestyle="--")
ax.text(1.06, y[-1] - 0.35, "1× = Benjamin", color=T["muted"], fontsize=8, va="center")
ax.set_yticks(y, [f"{r} · {l}" for r, l in cases], color=T["ink"])
ax.set_xlim(0.5, 8.5)
ax.set_ylim(y[-1] - 0.6, y[0] + 0.5)
ax.set_xlabel("Cluster count relative to v1.1 (Benjamin)")
ax.tick_params(axis="y", length=0)
ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", color="#94a3b8", markersize=9, label="Without singletons"),
                   plt.Line2D([], [], marker="o", ls="", markerfacecolor=tint("#94a3b8"),
                              markeredgecolor="#94a3b8", markersize=9, label="All clusters")],
          frameon=False, loc="lower right")
style(ax, grid_axis="x")
title(fig, "D · How much of the gap to Benjamin is singletons",
      "Fold-change in cluster count vs v1.1, with and without singleton clusters")
fig.tight_layout(rect=(0, 0, 1, 0.9))
save(fig, "D_foldchange_dumbbell")
