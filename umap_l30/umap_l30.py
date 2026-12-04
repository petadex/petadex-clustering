"""UMAP of the Run 2 30 % identity centroids (65,769 catalytic cores, v260701 clustering).

Embeddings: ESM C 600M (stock esmc_600m, esm==3.4.2), mean-pooled over residues, fp16 [n, 1152],
computed on the iGEM g5.2xlarge by ec2/embed_esmc.py. Inputs are the catalytic-core sequences
from run2/L30/reps/, not full ORFs.

UMAP settings match embedding-search_analysis/03_pfam_composition/scripts/09_umap.py:
n_neighbors=30, min_dist=0.1, metric=cosine, random_state=0.

Read it as a map, not a measurement: UMAP distances and cluster sizes are not metric-faithful.

Outputs
  results/umap_l30_coords.parquet   id, domain, source, component, length, x, y  (the fit is cached)
  figures/umap_l30_overview.{png,pdf,svg}
  figures/umap_l30_by_domain.{png,pdf,svg}
Env: conda env `umapviz` (umap-learn 0.5.12).  UMAP_TEST=1 = fake 3,000-point dry run to /tmp-free work/test/.
"""
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent
TEST = os.environ.get("UMAP_TEST") == "1"
EMB = D / "work/out"
RES = D / ("work/test" if TEST else "results")
FIG = D / ("work/test" if TEST else "figures")
RES.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
COORDS = RES / "umap_l30_coords.parquet"

INK, INK2, OTHER, SURF = "#0b0b0b", "#52514e", "#c9c8c2", "#fcfcfb"
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6"]  # fixed order

meta = pd.read_csv(D / "work/meta.tsv", sep="\t")

if COORDS.exists() and not TEST:
    df = pd.read_parquet(COORDS)
    print(f"reusing {len(df):,} saved coordinates")
else:
    if TEST:
        rng = np.random.default_rng(0)
        df = meta.sample(3000, random_state=0).reset_index(drop=True)
        X = rng.normal(size=(len(df), 1152)).astype(np.float32)
    else:
        idx = pd.read_csv(EMB / "index.tsv", sep="\t", dtype=str)       # row, method(=domain), id
        X = np.concatenate([np.load(f) for f in sorted(EMB.glob("emb_*.npy"))]).astype(np.float32)
        assert len(X) == len(idx) == len(meta), f"{len(X)} emb / {len(idx)} index / {len(meta)} meta"
        assert np.isfinite(X).all(), "non-finite embedding values"
        df = idx.rename(columns={"method": "domain"})[["id", "domain"]].merge(
            meta, on=["id", "domain"], how="left", validate="one_to_one")
        assert df.source.notna().all(), "index rows missing from meta.tsv"
    print(f"{X.shape[0]:,} points x {X.shape[1]} dims")
    import umap
    xy = umap.UMAP(n_neighbors=30, min_dist=0.1, metric="cosine", random_state=0,
                   verbose=True).fit_transform(X)
    df["x"], df["y"] = xy[:, 0], xy[:, 1]
    df.to_parquet(COORDS)

counts = df.domain.value_counts()                         # descending; ties broken by name below
order = sorted(counts.index, key=lambda d: (-counts[d], d))
top = order[:7]
colour = {d: SLOTS[i] for i, d in enumerate(top)}         # colour follows the domain, fixed by size rank here

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "svg.fonttype": "none",
                     "pdf.fonttype": 42, "axes.facecolor": SURF, "figure.facecolor": "white"})
sub = f"{len(df):,} centroids at 30 % identity (Run 2, v260701 catalytic cores); ESM C 600M mean-pooled, UMAP"


def bare(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def save(fig, stem):
    (FIG / "superseded_nn30_cosine").mkdir(parents=True, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(FIG / "superseded_nn30_cosine" / f"{stem}.{ext}", dpi=300, facecolor="white")
    plt.close(fig)


# ---- overview: 7 largest domains + Other, PAZy centroids ringed
fig, ax = plt.subplots(figsize=(7.2, 6.6))
fig.subplots_adjust(left=0.02, right=0.70, top=0.90, bottom=0.08)
oth = df[~df.domain.isin(top)]
ax.scatter(oth.x, oth.y, s=1.2, c=OTHER, alpha=0.6, linewidths=0, rasterized=True, zorder=0)
ax.scatter([], [], s=12, c=OTHER, label=f"other {len(order) - 7} domains ({len(oth):,})")
for z, d in enumerate(top, start=1):                      # largest first underneath, small on top
    g = df[df.domain == d]
    ax.scatter(g.x, g.y, s=1.2, c=colour[d], alpha=0.55, linewidths=0, rasterized=True, zorder=z)
for d in top:                                             # legend in descending size order
    ax.scatter([], [], s=12, c=colour[d], label=f"{d} ({counts[d]:,})")
pz = df[df.source == "pazy"]
ax.scatter(pz.x, pz.y, s=16, facecolor="none", edgecolor=INK, linewidths=0.6, zorder=20,
           label=f"centroid is a PAZy enzyme ({len(pz):,})")
h, l = ax.get_legend_handles_labels()
h, l = h[1:-1] + [h[0], h[-1]], l[1:-1] + [l[0], l[-1]]
leg = ax.legend(h, l, loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=7.4,
                labelspacing=0.55, handletextpad=0.5, markerscale=1.0)
for t in leg.get_texts():
    t.set_color(INK)
bare(ax)
ax.set_title("Superfamily centroids in ESM C embedding space", loc="left", fontsize=10.5,
             fontweight="bold", color=INK, pad=16)
ax.text(0, 1.015, sub, transform=ax.transAxes, color=INK2, fontsize=7.2)
fig.text(0.02, 0.02, "Coloured by CATH catalytic domain; the 7 largest domains get a colour, the rest are grey.\n"
         "UMAP distances and cluster sizes are not metric-faithful.", color=INK2, fontsize=6.4,
         va="bottom", linespacing=1.5)
save(fig, "umap_l30_overview")

# ---- small multiples: every domain highlighted against all points
n = len(order); cols = 5; rows = -(-n // cols)
fig, axes = plt.subplots(rows, cols, figsize=(10, 2.15 * rows + 0.6))
fig.subplots_adjust(left=0.01, right=0.99, top=1 - 0.6 / (2.15 * rows + 0.6), bottom=0.02,
                    wspace=0.04, hspace=0.18)
for ax, d in zip(axes.flat, order):
    ax.scatter(df.x, df.y, s=0.3, c=OTHER, alpha=0.5, linewidths=0, rasterized=True)
    g = df[df.domain == d]
    ax.scatter(g.x, g.y, s=1.5 if len(g) > 2000 else 3, c=colour.get(d, INK), alpha=0.7,
               linewidths=0, rasterized=True)
    ax.set_title(f"{d}  ({counts[d]:,})", loc="left", fontsize=7.6, color=INK, pad=3)
    bare(ax)
for ax in axes.flat[n:]:
    ax.set_visible(False)
fig.suptitle("Superfamily centroids by catalytic domain", x=0.01, ha="left", fontsize=10.5,
             fontweight="bold", color=INK)
save(fig, "umap_l30_by_domain")

print(df.groupby(["domain", "source"]).size().unstack(fill_value=0).loc[order].to_string())
print(f"wrote {COORDS} and figures in {FIG}")
