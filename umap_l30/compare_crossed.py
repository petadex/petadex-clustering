"""Crossed model x input test: is the atlas/L30 difference the model or the input set?

             atlas reps (64,730)          L30 cores (65,769)
  ESM-2 150M  atlas npz (S3, 2026-03)     crossed/out_esm2_l30  (atlas's embed_families.py, unchanged)
  ESM C 600M  crossed/out_esmc_atlas      work/out              (embed_esmc.py)

Per cell: 15-NN fold purity in embedding space (6 folds both sets contain; per-fold mean), nearest-
neighbour cosine distance (redundancy of the input set under that model), and an atlas-recipe UMAP
(n_neighbors 15, min_dist 0.1, euclidean, seed 42). Outputs results/crossed_*.tsv, figures/crossed_2x2.*
"""
from pathlib import Path

import numpy as np
import pandas as pd

import compare_atlas as ca        # reuses loaders, colours, fit/knn/purity helpers (fits are cached)

D = Path(__file__).resolve().parent
RES, FIG, C = D / "results", D / "figures", D / "crossed"
import matplotlib.pyplot as plt

# ESM-2 on L30: family_id = row number in work/inputs.faa == ca.l30 row order
z = np.load(C / "out_esm2_l30/l30_esm2.npz")
order = np.argsort(z["family_ids"])
X2L = z["embeddings"][order].astype(np.float32)
assert (z["family_ids"][order] == np.arange(len(ca.l30))).all()

# ESM C on atlas reps: index.tsv id = family_id; align to ca.atl row order
ix = pd.read_csv(C / "out_esmc_atlas/index.tsv", sep="\t")
XCA_raw = np.concatenate([np.load(f) for f in sorted((C / "out_esmc_atlas").glob("emb_*.npy"))]).astype(np.float32)
pos = pd.Series(np.arange(len(ix)), index=ix.id.astype(int))
XCA = XCA_raw[pos.loc[ca.atl.family_id].to_numpy()]

cells = {("ESM-2 150M", "atlas reps"): (ca.XA, ca.atl.domain, None),
         ("ESM-2 150M", "L30 cores"): (X2L, ca.l30.domain, "x2_l30"),
         ("ESM C 600M", "atlas reps"): (XCA, ca.atl.domain, "xc_atlas"),
         ("ESM C 600M", "L30 cores"): (ca.XL, ca.l30.domain, None)}
rows, per = [], {}
for (model, inp), (X, lab, tag) in cells.items():
    lab = np.asarray(lab)
    sh = np.isin(lab, ca.SHARED)
    p, m = ca.purity(ca.knn(X[sh]), lab[sh])
    per[(model, inp)] = p
    Xn = X / np.linalg.norm(X, axis=1, keepdims=True)
    nn1 = ca.NearestNeighbors(n_neighbors=2, metric="cosine", n_jobs=32).fit(Xn).kneighbors(Xn)[0][:, 1]
    row = dict(model=model, input=inp, fold_purity_6_shared=round(m, 4),
               nn1_cosine_dist_median=float(np.median(nn1)), nn1_cosine_dist_p10=float(np.percentile(nn1, 10)))
    if inp == "L30 cores":
        row["fold_purity_all_15"] = round(ca.purity(ca.knn(X), lab)[1], 4)
    rows.append(row)
t = pd.DataFrame(rows)
t.to_csv(RES / "crossed_metrics.tsv", sep="\t", index=False)
pd.DataFrame(per).to_csv(RES / "crossed_purity_by_fold.tsv", sep="\t")
pd.set_option("display.width", 200)
print(t.to_string(index=False)); print(pd.DataFrame(per).round(3).to_string())

xy = {("ESM-2 150M", "atlas reps"): ca.b, ("ESM C 600M", "L30 cores"): ca.c,
      ("ESM-2 150M", "L30 cores"): ca.fit(X2L, "x2_l30"), ("ESM C 600M", "atlas reps"): ca.fit(XCA, "xc_atlas")}
fig, axes = plt.subplots(2, 2, figsize=(10, 9.4))
fig.subplots_adjust(left=0.01, right=0.80, top=0.92, bottom=0.03, wspace=0.05, hspace=0.12)
allp = set()
for i, model in enumerate(["ESM-2 150M", "ESM C 600M"]):
    for j, inp in enumerate(["atlas reps", "L30 cores"]):
        ax = axes[i, j]; X, lab, _ = cells[(model, inp)]
        allp |= set(ca.draw(ax, xy[(model, inp)][:, 0], xy[(model, inp)][:, 1], lab, s=0.6, fs=5.6))
        pur = t[(t.model == model) & (t.input == inp)].fold_purity_6_shared.item()
        ax.set_title(f"{model} on {inp}   (fold purity, 6 shared folds: {pur:.2f})", loc="left",
                     fontsize=7.4, color=ca.INK, pad=3)
ca.legend(axes[0, 1], [o for o in ca.order + ["unassigned (TBD/NA)"] if o in allp],
          pd.concat([ca.l30.domain, ca.atl.domain]).value_counts())
fig.suptitle("Model vs input: same atlas UMAP settings in every panel", x=0.01, ha="left",
             fontsize=10.5, fontweight="bold", color=ca.INK)
fig.text(0.81, 0.03, "Fold purity = share of each point's 15\nnearest neighbours (embedding space)\n"
         "with the same fold, mean over folds.", color=ca.INK2, fontsize=6.2)
ca.save(fig, "crossed_2x2")
print("DONE")
