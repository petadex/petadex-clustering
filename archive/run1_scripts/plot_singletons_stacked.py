"""Option A, final: clusters per level with singletons stacked on top; light + dark, no title."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter

LEVELS = ["90%", "60%", "30%"]
RUNS = {  # run -> {level: (total clusters, singletons)}; Run 2 only re-did the 30 % level
    "v2 Run 1": {"90%": (30453501, 15564260), "60%": (2928810, 1019461), "30%": (167232, 56050)},
    "v2 Run 2": {"30%": (77524, 18348)},
    "v1.1 (Benjamin)": {"90%": (18172960, 9169319), "60%": (1814296, 571803), "30%": (22235, 2940)},
}
# PETadex canonical 3-colour data-viz set (vault: Rebuild-Aug-14/Color Palette.md)
COL = {"v2 Run 1": "#2e86ab", "v2 Run 2": "#a23b72", "v1.1 (Benjamin)": "#f18f01"}
THEMES = {  # PETadex web semantic tokens
    "light": dict(bg="#ffffff", ink="#0f172a", muted="#64748b", border="#e2e8f0"),
    "dark": dict(bg="#0b1120", ink="#e8edf5", muted="#94a3b8", border="#26334a"),
}
OUT = "/watson/rnalab/dzhu/petadex-clustering/results/figures/singletons_stacked"
comma = FuncFormatter(lambda v, _: f"{int(v):,}")


def tint(c, bg, a=0.4):
    """Blend colour c toward the background: the singleton (faded) share of a bar."""
    return tuple(a * x + (1 - a) * b for x, b in zip(to_rgb(c), to_rgb(bg)))


def render(name, t):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": t["ink"],
                         "axes.labelcolor": t["ink"], "xtick.color": t["muted"], "ytick.color": t["muted"]})
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.8), facecolor=t["bg"])
    for ax, lvl in zip(axes, LEVELS):
        ax.set_facecolor(t["bg"])
        runs = [r for r in RUNS if lvl in RUNS[r]]
        for i, r in enumerate(runs):
            tot, sing = RUNS[r][lvl]
            ax.bar(i, tot - sing, width=0.6, color=COL[r], edgecolor=t["bg"], linewidth=2)
            ax.bar(i, sing, bottom=tot - sing, width=0.6, color=tint(COL[r], t["bg"]),
                   edgecolor=t["bg"], linewidth=2)
            ax.text(i, tot * 1.01, f"{sing / tot:.1%}\nsingletons", ha="center", va="bottom",
                    fontsize=8, color=t["muted"])
        ax.set_xticks(range(len(runs)), [r.replace(" (", "\n(") for r in runs], color=t["ink"])
        ax.set_title(f"{lvl} identity", color=t["ink"], loc="left")
        ax.yaxis.set_major_formatter(comma)
        ax.set_ylim(0, max(RUNS[r][lvl][0] for r in runs) * 1.18)
        ax.tick_params(axis="x", length=0)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(t["border"])
        ax.grid(axis="y", color=t["border"], linewidth=0.8)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("Clusters")
    fig.legend(handles=[Patch(color="#94a3b8", label="Non-singleton (solid)"),
                        Patch(color=tint("#94a3b8", t["bg"]), label="Singleton (faded)")],
               loc="upper right", frameon=False, ncol=2, bbox_to_anchor=(0.99, 1.0),
               labelcolor=t["ink"])
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{OUT}_{name}.{ext}", dpi=200, facecolor=t["bg"])
    plt.close(fig)


for name, t in THEMES.items():
    render(name, t)
