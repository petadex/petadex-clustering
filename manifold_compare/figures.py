"""Report figures for the PHATE vs UMAP comparison. Reads coords/ and results/metrics_runs.tsv; writes figures/*.png."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd

D = Path(__file__).resolve().parent; FIG = D / "figures"; W = D / "work"
lab = pd.read_csv(W / "labels.tsv", sep="\t"); fold = lab.domain.to_numpy()
m = pd.read_csv(D / "results/metrics_runs.tsv", sep="\t")
inp = pd.read_csv(D / "results/input_space.tsv", sep="\t", index_col=0)

LIGHT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
DARK = ["#184f95", "#a8441a", "#0e6e4c", "#8a5d00", "#a8406b", "#3b2d8f", "#9c2a2a"]
order = lab.domain.value_counts().index.tolist()          # same fixed order as the umap_l30 figures
COL = {d: (LIGHT + DARK)[i] for i, d in enumerate(order)}
INK, INK2, GRID = "#1d1f23", "#5c6068", "#e3e4e7"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": GRID, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "figure.facecolor": "white"})
NAME = {("pca", "default"): "PCA", ("umap", "nn15"): "UMAP (atlas: nn 15)", ("umap", "nn50"): "UMAP nn 50",
        ("densmap", "nn15"): "densMAP", ("phate", "knn5"): "PHATE (knn 5, default)", ("phate", "knn15"): "PHATE knn 15",
        ("phate", "knn30"): "PHATE knn 30", ("tsne", "perp30"): "t-SNE (perplexity 30)", ("tsne", "perp100"): "t-SNE perplexity 100",
        ("pacmap", "default"): "PaCMAP", ("trimap", "default"): "TriMap"}
ROWS = list(NAME)
m["config"] = [NAME[(a, b)] for a, b in zip(m.method, m["setting"])]


def coords(emb, method, setting, seed=42):
    return np.load(D / "coords" / f"{emb}__{method}__{setting}__s{0 if method == 'pca' else seed}.npy")


def scatter(ax, Y, title, sub=None):
    for z, d in enumerate(order):
        k = fold == d
        ax.scatter(Y[k, 0], Y[k, 1], s=0.6 if k.sum() > 2000 else 1.6, c=COL[d], alpha=0.5, linewidths=0, rasterized=True, zorder=z)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal", adjustable="datalim")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title(title, loc="left", fontsize=9, fontweight="bold", color=INK, pad=12 if sub else 4)
    if sub:
        ax.text(0, 1.01, sub, transform=ax.transAxes, fontsize=6.8, color=INK2)


def legend_ax(ax):
    ax.axis("off")
    cnt = lab.domain.value_counts()
    for d in order:
        ax.scatter([], [], s=18, c=COL[d], label=f"{d} ({cnt[d]:,})")
    ax.legend(loc="center left", frameon=False, fontsize=7, labelspacing=0.45, handletextpad=0.3, title="CATH catalytic fold",
              title_fontsize=7.5, alignment="left")


def sub_for(emb, method, setting):
    r = m[(m.emb == emb) & (m.method == method) & (m["setting"] == setting)]
    return f"trust {r.trustworthiness.mean():.3f} · global ρ {r.pairdist_rho.mean():.2f} · discreteness ×{r.discreteness_ratio.mean():.2f}"


def grid(emb, cfgs, stem, ncol=4, w=11):
    n = len(cfgs) + 1; nrow = -(-n // ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(w, w / ncol * nrow * 0.98))
    fig.subplots_adjust(left=0.01, right=0.99, top=0.95, bottom=0.01, wspace=0.05, hspace=0.18)
    for ax, (a, b) in zip(axes.flat, cfgs):
        scatter(ax, coords(emb, a, b), NAME[(a, b)], sub_for(emb, a, b))
    legend_ax(axes.flat[len(cfgs)])
    for ax in axes.flat[len(cfgs) + 1:]:
        ax.axis("off")
    fig.savefig(FIG / f"{stem}.png", dpi=200); plt.close(fig)


DEF = [("pca", "default"), ("umap", "nn15"), ("densmap", "nn15"), ("phate", "knn5"), ("tsne", "perp30"), ("pacmap", "default"), ("trimap", "default")]
grid("esm2", DEF, "maps_esm2_defaults")
grid("esm2", [("umap", "nn50"), ("phate", "knn15"), ("phate", "knn30"), ("tsne", "perp100")], "maps_esm2_other_settings", ncol=5, w=13)
grid("esmcz", DEF, "maps_esmcz_defaults")

# ---- bridge centroids: input-space centroids whose 15-NN are mostly another fold, shown on UMAP and PHATE
nn = np.load(W / "hiNN_esm2.npy"); bridge = (fold[nn] == fold[:, None]).mean(1) < 0.5
fig, axes = plt.subplots(1, 3, figsize=(11.5, 4.2))
fig.subplots_adjust(left=0.01, right=0.99, top=0.88, bottom=0.02, wspace=0.05)
for ax, (a, b) in zip(axes, [("umap", "nn15"), ("phate", "knn5"), ("pca", "default")]):
    Y = coords("esm2", a, b)
    ax.scatter(Y[:, 0], Y[:, 1], s=0.4, c="#cfd1d6", alpha=0.6, linewidths=0, rasterized=True)
    ax.scatter(Y[bridge, 0], Y[bridge, 1], s=7, c=[COL[d] for d in fold[bridge]], edgecolor="white", linewidths=0.4, zorder=5)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal", adjustable="datalim")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title(NAME[(a, b)], loc="left", fontsize=9, fontweight="bold")
fig.suptitle(f"The {bridge.sum():,} bridge centroids (ESM-2 input-space 15-NN fold purity < 0.5), coloured by their own fold",
             x=0.01, ha="left", fontsize=9.5, color=INK)
fig.savefig(FIG / "bridges_esm2.png", dpi=200); plt.close(fig)

# ---- metric dot plot: mean over seeds (dot) and seed range (line); ESM-2 filled, ESM C z-scored hollow
MET = [("trustworthiness", "Trustworthiness (k 15)", "Q1 local"), ("continuity", "Continuity (k 15)", "Q1 local"),
       ("knn_recall", "15-NN recall", "Q1 local"), ("density_rho", "Local density ρ", "Q1 density"),
       ("pairdist_rho", "Pairwise distance ρ", "Q1 global"), ("folddist_rho", "Fold-to-fold distance ρ", "Q1 global"),
       ("discreteness_ratio", "Discreteness ratio (log)", "Q2"), ("fold_purity_macro", "2-D fold purity", "Q3 labels")]
EMB = {"esm2": ("#2a78d6", "ESM-2 cores (primary)"), "esmcz": ("#eb6834", "ESM C z-scored (defaults only)")}
fig, axes = plt.subplots(1, len(MET), figsize=(14, 4.6), sharey=True)
fig.subplots_adjust(left=0.13, right=0.995, top=0.82, bottom=0.12, wspace=0.12)
yy = {c: i for i, c in enumerate(NAME[r] for r in ROWS)}
for ax, (col, title, grp) in zip(axes, MET):
    for e, (c, _) in EMB.items():
        g = m[m.emb == e].groupby("config")[col].agg(["mean", "min", "max"])
        off = -0.17 if e == "esm2" else 0.17
        for cfg, r in g.iterrows():
            y = yy[cfg] + off
            ax.plot([r["min"], r["max"]], [y, y], color=c, lw=2, solid_capstyle="round", zorder=2)
            ax.scatter(r["mean"], y, s=26, facecolor=c if e == "esm2" else "white", edgecolor=c, linewidths=1.4, zorder=3)
    if col == "discreteness_ratio":
        ax.set_xscale("log"); ax.axvline(1, color=INK2, lw=0.8, ls=(0, (3, 2)))
        ax.set_xticks([0.5, 1, 2, 5, 10, 50]); ax.set_xticklabels(["0.5", "1", "2", "5", "10", "50"]); ax.minorticks_off()
    ax.set_title(title, fontsize=8, loc="left", color=INK, pad=14)
    ax.text(0, 1.015, grp, transform=ax.transAxes, fontsize=6.6, color=INK2)
    ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", labelsize=6.5)
axes[0].set_yticks(range(len(ROWS))); axes[0].set_yticklabels([NAME[r] for r in ROWS], fontsize=7.5); axes[0].invert_yaxis()
for e, (c, l) in EMB.items():
    axes[0].scatter([], [], s=26, facecolor=c if e == "esm2" else "white", edgecolor=c, linewidths=1.4, label=l)
fig.legend(loc="upper left", bbox_to_anchor=(0.005, 0.995), ncol=2, frameon=False, fontsize=7.5)
fig.text(0.995, 0.985, "Dot = mean of 3 seeds; line = range across seeds. Higher is better except the discreteness ratio, where 1 = same as input space.",
         ha="right", va="top", fontsize=6.8, color=INK2)
fig.savefig(FIG / "metrics_dotplot.png", dpi=200); plt.close(fig)
print("FIGURES DONE")
