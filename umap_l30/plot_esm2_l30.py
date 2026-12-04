"""Standalone overview of the L30 centroids with the atlas's full method: ESM-2 t30 150M (embed_families.py)
+ atlas UMAP (n_neighbors 15, min_dist 0.1, euclidean, seed 42). Fit cached by compare_crossed.py."""
import numpy as np, matplotlib.pyplot as plt
import compare_atlas as ca
xy = np.load(ca.RES / "compare_atlas_x2_l30.npy")
df = ca.l30.copy(); df["x"], df["y"] = xy[:, 0], xy[:, 1]
df.to_parquet(ca.RES / "esm2_atlasrecipe_coords.parquet")
fig, ax = plt.subplots(figsize=(7.6, 6.6)); fig.subplots_adjust(left=0.02, right=0.68, top=0.90, bottom=0.08)
present = ca.draw(ax, xy[:, 0], xy[:, 1], df.domain, s=1.2)
pz = (df.source == "pazy").to_numpy()
ax.scatter(xy[pz, 0], xy[pz, 1], s=16, facecolor="none", edgecolor=ca.INK, linewidths=0.6, zorder=40)
ca.legend(ax, present, df.domain.value_counts(), int(pz.sum()))
ax.set_title("Superfamily centroids in ESM-2 embedding space", loc="left", fontsize=10.5, fontweight="bold", color=ca.INK, pad=16)
ax.text(0, 1.015, f"{len(df):,} centroids at 30 % identity (Run 2, v260701 catalytic cores); ESM-2 150M mean-pooled; "
        "UMAP, atlas settings", transform=ax.transAxes, color=ca.INK2, fontsize=7)
fig.text(0.02, 0.02, "Same embedding model and UMAP settings as the PETadex atlas (esm2_t30_150M; n_neighbors 15, min_dist 0.1, "
         "euclidean, seed 42).\nUMAP distances and cluster sizes are not metric-faithful.", color=ca.INK2, fontsize=6.3, va="bottom", linespacing=1.5)
ca.save(fig, "umap_l30_esm2_atlasmethod_overview")
print("DONE esm2")
