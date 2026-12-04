"""Shared inputs and input-space reference values for the PHATE vs UMAP comparison (design: vault note
'Manifold Method Comparison (PHATE vs UMAP)', 2026-11-07).

Per embedding (esm2 = ESM-2 t30 cores, 640-d; esmcz = ESM C 600M cores z-scored per dim, 1152-d):
  work/X_<emb>.npy           input matrix, rows in work/labels.tsv order
  work/hiR_<emb>.npy         rank of every point from each of the 5,000 query points (input space, Euclidean; self = 0)
  work/hiNN_<emb>.npy        15 input-space nearest neighbours of every point (self excluded)
  work/pairs_hi_<emb>.npy    input-space distances for the 200,000 fixed random pairs
Shared: work/labels.tsv (id, domain, component), work/queries.npy (seed 0), work/pairs.npy (seed 0)
"""
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.neighbors import NearestNeighbors

D = Path(__file__).resolve().parent; W = D / "work"; U = D.parent / "umap_l30"
K, NQ, NP = 15, 5000, 200_000

meta = pd.read_csv(U / "work/meta.tsv", sep="\t")
idx = pd.read_csv(U / "work/out/index.tsv", sep="\t", dtype=str)
XC = np.concatenate([np.load(f) for f in sorted((U / "work/out").glob("emb_*.npy"))]).astype(np.float32)
df = idx.rename(columns={"method": "domain"})[["id", "domain"]].merge(meta, on=["id", "domain"], how="left", validate="one_to_one")
assert len(df) == len(XC) == 65769 and df.component.notna().all()
z = np.load(U / "crossed/out_esm2_l30/l30_esm2.npz")
o = np.argsort(z["family_ids"])
assert (np.sort(z["family_ids"]) == np.arange(len(df))).all()   # family_ids = integer row numbers of work/inputs.faa
X2 = z["embeddings"][o].astype(np.float32)          # row order == work/out index order (as in umap_l30 scripts)
Xz = (XC - XC.mean(0)) / (XC.std(0) + 1e-6)
df[["id", "domain", "component", "source", "length"]].to_csv(W / "labels.tsv", sep="\t", index=False)

N = len(df); rng = np.random.default_rng(0)
q = np.sort(rng.choice(N, NQ, replace=False)); np.save(W / "queries.npy", q)
pairs = rng.integers(0, N, size=(NP * 2, 2)); pairs = pairs[pairs[:, 0] != pairs[:, 1]][:NP]; np.save(W / "pairs.npy", pairs)

for name, X in [("esm2", X2), ("esmcz", Xz)]:
    np.save(W / f"X_{name}.npy", X)
    sq = (X.astype(np.float64) ** 2).sum(1)
    R = np.empty((NQ, N), dtype=np.int32)
    for s in range(0, NQ, 250):
        qq = q[s:s + 250]
        d = sq[qq, None] + sq[None, :] - 2 * X[qq].astype(np.float64) @ X.T.astype(np.float64)
        d[np.arange(len(qq)), qq] = -1.0                                     # self ranks first (rank 0)
        R[s:s + 250][np.arange(len(qq))[:, None], np.argsort(d, 1, kind="stable")] = np.arange(N, dtype=np.int32)[None, :]
    np.save(W / f"hiR_{name}.npy", R)
    nn = NearestNeighbors(n_neighbors=K + 1, n_jobs=64).fit(X).kneighbors(X, return_distance=False)
    np.save(W / f"hiNN_{name}.npy", nn[:, 1:].astype(np.int32))
    np.save(W / f"pairs_hi_{name}.npy", np.linalg.norm(X[pairs[:, 0]] - X[pairs[:, 1]], axis=1))
    print(name, X.shape, "done", flush=True)
print("PREP DONE")
