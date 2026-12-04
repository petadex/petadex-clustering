"""One 2-D layout: python embed.py <emb> <method> <setting> <seed>  ->  coords/<emb>__<method>__<setting>__s<seed>.npy (+ .json timing)
Settings are the pre-registered grid (vault note, Design > Methods and settings)."""
import json, os, random, sys, time
from pathlib import Path
import numpy as np

D = Path(__file__).resolve().parent
emb, method, setting, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
out = D / "coords" / f"{emb}__{method}__{setting}__s{seed}.npy"
X = np.load(D / "work" / f"X_{emb}.npy")
if os.environ.get("SMOKE"):                       # dry run: 3,000 rows, output to $SMOKE
    X = X[np.random.default_rng(0).choice(len(X), 3000, replace=False)]
    out = Path(os.environ["SMOKE"]) / out.name
NT = int(os.environ.get("NTHREADS", "16"))
if out.exists():
    sys.exit(0)
np.random.seed(seed); random.seed(seed)
t0 = time.time()
if method == "pca":
    from sklearn.decomposition import PCA
    Y = PCA(2, random_state=0).fit_transform(X)
elif method in ("umap", "densmap"):
    import umap
    nn = int(setting.split("nn")[1])
    Y = umap.UMAP(n_neighbors=nn, min_dist=0.1, metric="euclidean", random_state=seed,
                  densmap=(method == "densmap")).fit_transform(X)
elif method == "phate":
    import phate
    Y = phate.PHATE(n_components=2, knn=int(setting.split("knn")[1]), random_state=seed, n_jobs=NT, verbose=0).fit_transform(X)
elif method == "tsne":
    from openTSNE import TSNE
    Y = np.asarray(TSNE(perplexity=float(setting.split("perp")[1]), initialization="pca", n_jobs=NT, random_state=seed).fit(X))
elif method == "pacmap":
    import pacmap
    Y = pacmap.PaCMAP(n_components=2, random_state=seed).fit_transform(X)
elif method == "trimap":
    import trimap
    Y = trimap.TRIMAP(n_dims=2).fit_transform(X)
else:
    raise SystemExit(f"unknown method {method}")
Y = np.asarray(Y, dtype=np.float32)
assert Y.shape == (len(X), 2) and np.isfinite(Y).all()
np.save(out, Y)
json.dump({"emb": emb, "method": method, "setting": setting, "seed": seed, "seconds": round(time.time() - t0, 1)},
          open(out.with_suffix(".json"), "w"))
print("ok", out.name, round(time.time() - t0, 1))
