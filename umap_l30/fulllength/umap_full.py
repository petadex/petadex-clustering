"""UMAP of the 65,769 L30 centroids embedded as FULL-LENGTH proteins (ESM C 600M, stock esmc_600m).

Inputs: fulllength/out (emb_*.npy + index.tsv from ec2/embed_esmc.py on fulllength/inputs_full.faa;
127 proteins > 2,046 aa were cropped to a 2,046-aa window centred on the catalytic core, see cropped.tsv).
UMAP = the atlas settings (n_neighbors 15, min_dist 0.1, euclidean, seed 42), as the core maps.
Compares embedding-space 15-NN fold purity with the core embeddings (ESM C cores, ESM-2 cores).
Outputs: fulllength/results/*, figures/umap_l30_full_esmc_{overview,by_domain}.*
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import umap
from sklearn.neighbors import NearestNeighbors

D = Path(__file__).resolve().parents[1]
F = D / "fulllength"
RES = F / "results"; RES.mkdir(exist_ok=True)
FIG = D / "figures" / "esmc_full_length"; FIG.mkdir(parents=True, exist_ok=True)

meta = pd.read_csv(D / "work/meta.tsv", sep="\t")
idx = pd.read_csv(F / "out/index.tsv", sep="\t", dtype=str)
XF = np.concatenate([np.load(f) for f in sorted((F / "out").glob("emb_*.npy"))]).astype(np.float32)
df = idx.rename(columns={"method": "domain"})[["id", "domain"]].merge(meta, on=["id", "domain"], how="left", validate="one_to_one")
assert len(df) == len(XF) == 65769 and np.isfinite(XF).all()
chk = pd.read_csv(F / "full_length_check.tsv", sep="\t")[["id", "full_len"]]
df = df.merge(chk, on="id", how="left")

# core embeddings, aligned to this order
core_idx = pd.read_csv(D / "work/out/index.tsv", sep="\t", dtype=str)
XC = np.concatenate([np.load(f) for f in sorted((D / "work/out").glob("emb_*.npy"))]).astype(np.float32)
pos = pd.Series(np.arange(len(core_idx)), index=core_idx.id)
XC = XC[pos.loc[df.id].to_numpy()]
z = np.load(D / "crossed/out_esm2_l30/l30_esm2.npz")
X2 = z["embeddings"][np.argsort(z["family_ids"])].astype(np.float32)    # row order = work/inputs.faa = core index order
X2 = X2[pos.loc[df.id].to_numpy()]

lab = df.domain.to_numpy()
TRIO = ["abhydrolase", "betalactamase", "metallo-phosphatase", "sgnh-hydrolase", "amidase-signature", "d-ala-esterase"]


def per_domain(X):
    nn = NearestNeighbors(n_neighbors=16, n_jobs=32).fit(X).kneighbors(X, return_distance=False)[:, 1:]
    same = (lab[nn] == lab[:, None]).mean(1)
    return pd.Series(same).groupby(lab).mean(), pd.Series(same < 0.5).groupby(lab).mean()


rows = {}
for name, X in [("ESM C, full length", XF), ("ESM C, cores", XC), ("ESM-2, cores", X2)]:
    pur, mis = per_domain(X)
    rows[name] = {"fold purity, all 15 (mean over domains)": pur.mean(),
                  "fold purity, 6 hydrolase-like folds": pur.loc[TRIO].mean(),
                  **{f"misplaced % {d}": 100 * mis.loc[d] for d in TRIO}}
m = pd.DataFrame(rows).round(3)
m.to_csv(RES / "full_vs_core_purity.tsv", sep="\t")
pd.set_option("display.width", 200)
print(m.to_string())

out = RES / "umap_full_esmc.npy"
if out.exists():
    xy = np.load(out)
else:
    xy = umap.UMAP(n_neighbors=15, min_dist=0.1, metric="euclidean", random_state=42, verbose=True).fit_transform(XF)
    np.save(out, xy)
df["x"], df["y"] = xy[:, 0], xy[:, 1]
df.drop(columns=[]).to_parquet(RES / "umap_full_esmc_coords.parquet")

# ---- figures (same palette, order and labelling as the core atlas-recipe figures)
LIGHT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
DARK = ["#184f95", "#a8441a", "#0e6e4c", "#8a5d00", "#a8406b", "#3b2d8f", "#9c2a2a"]
order = df.domain.value_counts().index.tolist()
COL = {d: (LIGHT + DARK)[i] for i, d in enumerate(order)}
INK, INK2, SURF = "#0b0b0b", "#52514e", "#fcfcfb"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42,
                     "axes.facecolor": SURF, "figure.facecolor": "white"})
x, y = xy[:, 0], xy[:, 1]
nn2 = NearestNeighbors(n_neighbors=16).fit(xy).kneighbors(xy, return_distance=False)[:, 1:]
same2 = (lab[nn2] == lab[:, None]).mean(1)


def bare(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


fig, ax = plt.subplots(figsize=(7.6, 6.6))
fig.subplots_adjust(left=0.02, right=0.68, top=0.90, bottom=0.08)
for z_, d in enumerate(order):
    k = lab == d
    ax.scatter(x[k], y[k], s=1.2, c=COL[d], alpha=0.55, linewidths=0, rasterized=True, zorder=z_)
x0, x1 = np.percentile(x, [1, 99])
for d in order:
    k = lab == d
    if k.sum() < 15 or same2[k].mean() <= 0.7:
        continue
    mx, my = np.median(x[k]), np.median(y[k]); rel = (mx - x0) / (x1 - x0)
    ha, dx = ("left", 6) if rel < 0.15 else (("right", -6) if rel > 0.85 else ("center", 0))
    ax.annotate(d, (mx, my), xytext=(dx, 0), textcoords="offset points", fontsize=6.4, color=INK, ha=ha, va="center",
                zorder=50, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75))
pz = (df.source == "pazy").to_numpy()
ax.scatter(x[pz], y[pz], s=16, facecolor="none", edgecolor=INK, linewidths=0.6, zorder=40)
cnt = df.domain.value_counts()
for d in order:
    ax.scatter([], [], s=14, c=COL[d], label=f"{d} ({cnt[d]:,})")
ax.scatter([], [], s=16, facecolor="none", edgecolor=INK, linewidths=0.6, label=f"centroid is a PAZy enzyme ({pz.sum():,})")
leg = ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=7.2, labelspacing=0.5, handletextpad=0.4)
bare(ax)
ax.set_title("Superfamily centroids, full-length proteins", loc="left", fontsize=10.5, fontweight="bold", color=INK, pad=16)
ax.text(0, 1.015, f"{len(df):,} centroids at 30 % identity (Run 2, v260701), embedded as full-length proteins; ESM C 600M; "
        "UMAP, atlas settings", transform=ax.transAxes, color=INK2, fontsize=7)
fig.text(0.02, 0.02, "Full-length ORF/protein per centroid (median 349 aa); 127 proteins > 2,046 aa cropped to a window centred on the "
         "catalytic core.\nUMAP n_neighbors 15, min_dist 0.1, euclidean, seed 42. UMAP distances and cluster sizes are not metric-faithful.",
         color=INK2, fontsize=6.0, va="bottom", linespacing=1.5)
for ext in ("png", "svg"):
    fig.savefig(FIG / f"umap_l30_full_esmc_overview.{ext}", dpi=300, facecolor="white")
plt.close(fig)

n = len(order); cols = 5; rows_ = -(-n // cols)
fig, axes = plt.subplots(rows_, cols, figsize=(10, 2.15 * rows_ + 0.6))
fig.subplots_adjust(left=0.01, right=0.99, top=1 - 0.6 / (2.15 * rows_ + 0.6), bottom=0.02, wspace=0.04, hspace=0.18)
for ax, d in zip(axes.flat, order):
    ax.scatter(x, y, s=0.3, c="#c9c8c2", alpha=0.5, linewidths=0, rasterized=True)
    k = lab == d
    ax.scatter(x[k], y[k], s=1.5 if k.sum() > 2000 else 3, c=COL[d], alpha=0.75, linewidths=0, rasterized=True)
    ax.set_title(f"{d}  ({cnt[d]:,})", loc="left", fontsize=7.6, color=INK, pad=3)
    bare(ax)
for ax in axes.flat[n:]:
    ax.set_visible(False)
fig.suptitle("Full-length superfamily centroids by catalytic domain (ESM C 600M, atlas UMAP settings)", x=0.01, ha="left",
             fontsize=10.5, fontweight="bold", color=INK)
for ext in ("png", "svg"):
    fig.savefig(FIG / f"umap_l30_full_esmc_by_domain.{ext}", dpi=300, facecolor="white")
print("DONE")
