"""Atlas recipe on the Run 2 L30 centroids, and why the RDS atlas looks so different.

Atlas recipe (igem-toronto resources/260317_issue13_esmlandscape/notebooks/umap_vis.ipynb):
bare `umap.UMAP()` = n_neighbors=15, min_dist=0.1, metric=euclidean, no seed, on raw mean-pooled
ESM-2 t30 150M embeddings (640-d) of 64,730 legacy family representatives (full ORFs). Issue 75
(run_umap.py) pinned the same settings with random_state=42; we use that seed.

Layouts (all with the atlas recipe):
  a  RDS family_umap_coordinates, as stored
  b  atlas embeddings re-fitted here (checks the recipe reproduces a)
  c  L30, all 15 domains (65,769 ESM C 600M core embeddings) -> the new main map
  d  L30 restricted to the 6 folds the atlas contains (input-composition control)
Metrics: 15-NN agreement between layouts; domain silhouette in 2-D; 15-NN domain purity in the
original embedding space (separation before UMAP).

Outputs: results/atlas_recipe_coords.parquet (c), results/compare_atlas_*.{parquet,tsv},
figures/umap_l30_atlasrecipe_{overview,by_domain}.*, figures/compare_atlas.*
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import umap
from sklearn.metrics import silhouette_score
from sklearn.neighbors import NearestNeighbors

D = Path(__file__).resolve().parent
W, RES, FIG = D / "work", D / "results", D / "figures"
RECIPE = dict(n_neighbors=15, min_dist=0.1, metric="euclidean", random_state=42)
RNG = np.random.default_rng(0)

CATH = {"3.40.50.1820": "abhydrolase", "3.40.710.10": "betalactamase", "3.90.1300.10": "amidase-signature",
        "2.40.10.10": "trypsin-like", "2.60.40.420": "cupredoxins", "3.60.70.12": "d-ala-esterase"}
SHARED = list(CATH.values())

# ---------------- inputs
meta = pd.read_csv(W / "meta.tsv", sep="\t")
idx = pd.read_csv(W / "out/index.tsv", sep="\t", dtype=str)
XL = np.concatenate([np.load(f) for f in sorted((W / "out").glob("emb_*.npy"))]).astype(np.float32)
l30 = idx.rename(columns={"method": "domain"})[["id", "domain"]].merge(
    meta, on=["id", "domain"], how="left", validate="one_to_one")
assert len(l30) == len(XL) == 65769

npz = np.load(W / "atlas/family_embeddings.npz", allow_pickle=True)
XA = npz["embeddings"].astype(np.float32)
rds = pd.read_csv(W / "atlas/family_atlas.tsv", sep="\t", skipfooter=1, engine="python")
rds = rds.loc[:, ~rds.columns.duplicated()]
atl = pd.DataFrame({"family_id": npz["family_ids"].astype(int)}).merge(rds, on="family_id", how="left",
                                                                      validate="one_to_one")
assert atl.umap_x.notna().all(), "atlas embedding families missing from RDS"
atl["domain"] = atl.cath_domain.map(CATH).fillna("unassigned (TBD/NA)")
print(f"L30 {XL.shape}, atlas {XA.shape}; atlas domains:\n{atl.domain.value_counts().to_string()}")


def fit(X, tag):
    out = RES / f"compare_atlas_{tag}.npy"
    if out.exists():
        return np.load(out)
    print(f"UMAP {tag} {X.shape}", flush=True)
    xy = umap.UMAP(**RECIPE).fit_transform(X)
    np.save(out, xy)
    return xy


def knn(X, k=15, metric="euclidean"):
    return NearestNeighbors(n_neighbors=k + 1, metric=metric, n_jobs=32).fit(X).kneighbors(
        X, return_distance=False)[:, 1:]


def overlap(A, B):                                   # mean fraction of shared 15-NN
    return float(np.mean([len(set(a) & set(b)) / len(a) for a, b in zip(A, B)]))


def purity(nn, labels):                              # per-domain mean, then averaged (balance-robust)
    lab = np.asarray(labels)
    same = (lab[nn] == lab[:, None]).mean(1)
    per = pd.Series(same).groupby(lab).mean()
    return per, float(per.mean())


def sil(xy, labels, n=15000):
    lab = np.asarray(labels)
    s = RNG.choice(len(lab), min(n, len(lab)), replace=False)
    return float(silhouette_score(xy[s], lab[s]))


# ---------------- fits
a = atl[["umap_x", "umap_y"]].to_numpy()
b = fit(XA, "b_atlas_refit")
c = fit(XL, "c_l30_all")
shared_mask = l30.domain.isin(SHARED).to_numpy()
d = fit(XL[shared_mask], "d_l30_shared")
l30["x"], l30["y"] = c[:, 0], c[:, 1]
l30.to_parquet(RES / "atlas_recipe_coords.parquet")

# ---------------- metrics
rows = []
nn_a, nn_b = knn(a), knn(b)
rows.append(("2-D 15-NN agreement, RDS atlas vs refit (seed 42)", overlap(nn_a, nn_b)))
rand = RNG.permutation(len(a))
rows.append(("  baseline: RDS atlas vs shuffled points", overlap(nn_a, nn_b[rand])))

atl_sh = atl.domain.isin(SHARED).to_numpy()
for name, xy, lab in [("a RDS atlas", a[atl_sh], atl.domain[atl_sh]),
                      ("b atlas refit", b[atl_sh], atl.domain[atl_sh]),
                      ("c L30 all-domain fit (shared folds only)", c[shared_mask], l30.domain[shared_mask]),
                      ("d L30 shared-folds fit", d, l30.domain[shared_mask])]:
    rows.append((f"2-D domain silhouette, 6 shared folds: {name}", sil(xy, lab)))
rows.append(("2-D domain silhouette, all 15 domains: c L30", sil(c, l30.domain)))

hd = {}
for name, X, lab in [("atlas ESM-2 150M", XA[atl_sh], atl.domain[atl_sh]),
                     ("L30 ESM C 600M", XL[shared_mask], l30.domain[shared_mask])]:
    for metric in ("euclidean", "cosine"):
        per, mean = purity(knn(X, metric=metric), lab)
        hd[(name, metric)] = per
        rows.append((f"embedding-space 15-NN domain purity ({metric}), 6 shared folds: {name}", mean))

# anisotropy: how much one direction dominates the raw vectors (mean-pooled PLMs are known for this)
for name, X in [("atlas ESM-2 150M", XA), ("L30 ESM C 600M", XL)]:
    s = X[RNG.choice(len(X), 5000, replace=False)]
    sn = s / np.linalg.norm(s, axis=1, keepdims=True)
    cos = sn @ sn.T
    rows.append((f"mean pairwise cosine similarity (random 5k): {name}", float(cos[np.triu_indices(5000, 1)].mean())))
    ev = np.linalg.svd(s - s.mean(0), compute_uv=False) ** 2
    rows.append((f"variance in top PC: {name}", float(ev[0] / ev.sum())))

m = pd.DataFrame(rows, columns=["metric", "value"])
m.to_csv(RES / "compare_atlas_metrics.tsv", sep="\t", index=False)
pd.DataFrame(hd).to_csv(RES / "compare_atlas_purity_by_domain.tsv", sep="\t")
pd.set_option("display.width", 200, "display.max_colwidth", 120)
print(m.to_string(index=False))
print(pd.DataFrame(hd).round(3).to_string())
comp = pd.concat({"atlas": atl.domain.value_counts(normalize=True),
                  "L30": l30.domain.value_counts(normalize=True)}, axis=1).fillna(0).round(4)
comp.to_csv(RES / "compare_atlas_composition.tsv", sep="\t")
print(comp.to_string())

# ---------------- colours: 8 palette slots + the same hues one step darker; every domain direct-labelled
LIGHT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
DARK = ["#184f95", "#a8441a", "#0e6e4c", "#8a5d00", "#a8406b", "#3b2d8f", "#9c2a2a"]
order = l30.domain.value_counts().index.tolist()          # descending size
COL = {dom: (LIGHT + DARK)[i] for i, dom in enumerate(order)}
COL["unassigned (TBD/NA)"] = "#b9b8b2"
INK, INK2, SURF = "#0b0b0b", "#52514e", "#fcfcfb"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "svg.fonttype": "none",
                     "pdf.fonttype": 42, "axes.facecolor": SURF, "figure.facecolor": "white"})


def bare(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values():
        s_.set_visible(False)


def draw(ax, x, y, lab, s=1.0, labels=True, fs=6.4):
    lab = pd.Series(np.asarray(lab))
    present = [o for o in order + ["unassigned (TBD/NA)"] if o in set(lab)]
    for z, dom in enumerate(present):                     # largest underneath
        k = (lab == dom).to_numpy()
        ax.scatter(x[k], y[k], s=s, c=COL[dom], alpha=0.55, linewidths=0, rasterized=True, zorder=z)
    if labels:     # label only domains that form their own island (2-D 15-NN purity > 0.7)
        xy = np.c_[x, y]
        nn = knn(xy)
        L = lab.to_numpy()
        same = (L[nn] == L[:, None]).mean(1)
        x0, x1 = np.percentile(x, [1, 99]); y0, y1 = np.percentile(y, [1, 99])
        for dom in present:
            k = L == dom
            if k.sum() < 15 or same[k].mean() <= 0.7:
                continue
            mx, my = np.median(x[k]), np.median(y[k])
            rel = (mx - x0) / (x1 - x0)                  # near an edge: label beside the island, inward
            ha, dx = ("left", 6) if rel < 0.15 else (("right", -6) if rel > 0.85 else ("center", 0))
            ax.annotate(dom, (mx, my), xytext=(dx, 0), textcoords="offset points", fontsize=fs, color=INK,
                        ha=ha, va="center", zorder=50,
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75))
    bare(ax)
    return present


SUBDIR = {"umap_l30_atlasrecipe": "esmc_cores", "umap_l30_esm2": "esm2_cores", "compare_atlas": "diagnostics",
          "crossed_2x2": "diagnostics"}


def save(fig, stem):
    sub = next((v for k, v in SUBDIR.items() if stem.startswith(k)), "")
    (FIG / sub).mkdir(parents=True, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(FIG / sub / f"{stem}.{ext}", dpi=300, facecolor="white")
    plt.close(fig)


def legend(ax, present, counts, pz=None):
    for dom in present:
        ax.scatter([], [], s=14, c=COL[dom], label=f"{dom} ({counts[dom]:,})")
    if pz is not None:
        ax.scatter([], [], s=16, facecolor="none", edgecolor=INK, linewidths=0.6,
                   label=f"centroid is a PAZy enzyme ({pz:,})")
    leg = ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=7.2,
                    labelspacing=0.5, handletextpad=0.4)
    for t in leg.get_texts():
        t.set_color(INK)


# main overview, every domain coloured
cnt = l30.domain.value_counts()
fig, ax = plt.subplots(figsize=(7.6, 6.6))
fig.subplots_adjust(left=0.02, right=0.68, top=0.90, bottom=0.08)
present = draw(ax, c[:, 0], c[:, 1], l30.domain, s=1.2)
pz = l30.source == "pazy"
ax.scatter(c[pz, 0], c[pz, 1], s=16, facecolor="none", edgecolor=INK, linewidths=0.6, zorder=40)
legend(ax, present, cnt, int(pz.sum()))
ax.set_title("Superfamily centroids in ESM C embedding space", loc="left", fontsize=10.5,
             fontweight="bold", color=INK, pad=16)
ax.text(0, 1.015, f"{len(l30):,} centroids at 30 % identity (Run 2, v260701 catalytic cores); ESM C 600M "
        "mean-pooled; UMAP, atlas settings", transform=ax.transAxes, color=INK2, fontsize=7)
fig.text(0.02, 0.02, "UMAP as the PETadex atlas: n_neighbors 15, min_dist 0.1, euclidean, seed 42. Coloured by "
         "catalytic domain.\nUMAP distances and cluster sizes are not metric-faithful.", color=INK2,
         fontsize=6.3, va="bottom", linespacing=1.5)
save(fig, "umap_l30_atlasrecipe_overview")

# small multiples
n = len(order); cols = 5; rows_ = -(-n // cols)
fig, axes = plt.subplots(rows_, cols, figsize=(10, 2.15 * rows_ + 0.6))
fig.subplots_adjust(left=0.01, right=0.99, top=1 - 0.6 / (2.15 * rows_ + 0.6), bottom=0.02, wspace=0.04, hspace=0.18)
for ax, dom in zip(axes.flat, order):
    ax.scatter(c[:, 0], c[:, 1], s=0.3, c="#c9c8c2", alpha=0.5, linewidths=0, rasterized=True)
    k = (l30.domain == dom).to_numpy()
    ax.scatter(c[k, 0], c[k, 1], s=1.5 if k.sum() > 2000 else 3, c=COL[dom], alpha=0.75, linewidths=0,
               rasterized=True)
    ax.set_title(f"{dom}  ({cnt[dom]:,})", loc="left", fontsize=7.6, color=INK, pad=3)
    bare(ax)
for ax in axes.flat[n:]:
    ax.set_visible(False)
fig.suptitle("Superfamily centroids by catalytic domain (atlas UMAP settings)", x=0.01, ha="left",
             fontsize=10.5, fontweight="bold", color=INK)
save(fig, "umap_l30_atlasrecipe_by_domain")

# comparison panel
fig, axes = plt.subplots(2, 2, figsize=(10, 9.4))
fig.subplots_adjust(left=0.01, right=0.80, top=0.92, bottom=0.03, wspace=0.05, hspace=0.12)
panels = [(axes[0, 0], a, atl.domain, f"a  RDS atlas as stored ({len(atl):,} legacy family representatives, ESM-2 150M)"),
          (axes[0, 1], b, atl.domain, "b  same embeddings, atlas settings refitted here"),
          (axes[1, 0], c, l30.domain, f"c  Run 2 L30 centroids, all 15 domains ({len(l30):,}, ESM C 600M, cores)"),
          (axes[1, 1], d, l30.domain[shared_mask], f"d  L30, only the 6 folds the atlas contains ({shared_mask.sum():,})")]
allp = set()
for ax, xy, lab, title in panels:
    allp |= set(draw(ax, xy[:, 0], xy[:, 1], lab, s=0.6, fs=5.6))
    ax.set_title(title, loc="left", fontsize=7.4, color=INK, pad=3)
legend(axes[0, 1], [o for o in order + ["unassigned (TBD/NA)"] if o in allp],
       pd.concat([l30.domain, atl.domain]).value_counts())
fig.suptitle("Why the atlas and the L30 map look different (all panels: atlas UMAP settings)", x=0.01,
             ha="left", fontsize=10.5, fontweight="bold", color=INK)
fig.text(0.81, 0.03, "Legend counts are atlas families\nplus L30 centroids combined.", color=INK2, fontsize=6.2)
save(fig, "compare_atlas")
print("DONE")
