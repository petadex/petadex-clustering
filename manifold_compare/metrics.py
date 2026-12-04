"""Pre-registered metrics for every layout in coords/ (vault note, Design > Questions and metrics).
Writes results/metrics_runs.tsv (one row per layout) and results/input_space.tsv (input-space Q2 values)."""
import os
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

D = Path(__file__).resolve().parent; W = D / "work"; K = 15
lab = pd.read_csv(W / "labels.tsv", sep="\t")
fold, comp = lab.domain.to_numpy(), lab.component.to_numpy()
N = len(lab); q = np.load(W / "queries.npy"); pairs = np.load(W / "pairs.npy")
folds = sorted(set(fold)); iu = np.triu_indices(len(folds), 1)
NORM = 2.0 / (K * (2 * N - 3 * K - 1))


def label_stats(nn):
    same = fold[nn] == fold[:, None]
    pur = same.mean(1)
    return {"cross_fold_edge_rate": 1 - same.mean(), "bridge_share": (pur < 0.5).mean(),
            "fold_purity_macro": pd.Series(pur).groupby(fold).mean().mean(),
            "component_purity": (comp[nn] == comp[:, None]).mean()}


def fold_means(M):
    return np.stack([M[fold == f].mean(0) for f in folds])


def dist_upper(C):
    return np.linalg.norm(C[:, None] - C[None], axis=2)[iu]


cache = {}
def hi(emb):
    if emb not in cache:
        X = np.load(W / f"X_{emb}.npy")
        R = np.load(W / f"hiR_{emb}.npy", mmap_mode="r")
        nnq = np.load(W / f"hiNN_{emb}.npy")[q]                       # input-space 15-NN of the queries
        sq = (X.astype(np.float64) ** 2).sum(1)
        kd = np.sqrt(np.maximum(sq[q] + sq[nnq[:, -1]] - 2 * np.einsum("ij,ij->i", X[q].astype(np.float64), X[nnq[:, -1]].astype(np.float64)), 0))
        cache[emb] = dict(R=R, nnq=nnq, kdist=kd, pairs=np.load(W / f"pairs_hi_{emb}.npy"),
                          fold_d=dist_upper(fold_means(X.astype(np.float64))),
                          lab=label_stats(np.load(W / f"hiNN_{emb}.npy")))
    return cache[emb]


def layout_metrics(emb, Y):
    h = hi(emb); Y = Y.astype(np.float64)
    tree = cKDTree(Y)
    d_all, nn_all = tree.query(Y, K + 1, workers=32)
    lo_nn = nn_all[:, 1:]
    T = C = rec = 0.0
    for s in range(0, len(q), 500):
        qq = q[s:s + 500]; Rhi = np.asarray(h["R"][s:s + 500]); hn = h["nnq"][s:s + 500]
        dlo = np.sqrt(((Y[qq, None, :] - Y[None, :, :]) ** 2).sum(2))
        dlo[np.arange(len(qq)), qq] = -1.0
        ln = lo_nn[qq]
        # trustworthiness: 2-D neighbours that are not input-space neighbours, penalised by input-space rank
        rhi = np.take_along_axis(Rhi, ln, 1); T += np.clip(rhi - K, 0, None).sum()
        # continuity: input-space neighbours missing from the 2-D neighbourhood, penalised by 2-D rank
        rlo = (dlo[:, None, :] < np.take_along_axis(dlo, hn, 1)[:, :, None]).sum(2)   # self (-1) counts -> rank from 1
        C += np.clip(rlo - K, 0, None).sum()
        rec += sum(len(set(a) & set(b)) for a, b in zip(ln, hn))
    nq = len(q)
    out = {"trustworthiness": 1 - NORM * T / nq, "continuity": 1 - NORM * C / nq, "knn_recall": rec / (nq * K),
           "density_rho": spearmanr(np.log(h["kdist"] + 1e-12), np.log(d_all[q, K] + 1e-12))[0],
           "pairdist_rho": spearmanr(h["pairs"], np.linalg.norm(Y[pairs[:, 0]] - Y[pairs[:, 1]], axis=1))[0],
           "folddist_rho": spearmanr(h["fold_d"], dist_upper(fold_means(Y)))[0]}
    ls = label_stats(lo_nn)
    out.update(ls)
    out["discreteness_ratio"] = ls["cross_fold_edge_rate"] / h["lab"]["cross_fold_edge_rate"]
    return out


if __name__ == "__main__":
    res = D / "results" / "metrics_runs.tsv"
    done = pd.read_csv(res, sep="\t") if res.exists() else pd.DataFrame(columns=["file"])
    rows = done.to_dict("records")
    for f in sorted((D / "coords").glob("*.npy")):
        if f.name in set(done.file):
            continue
        emb, method, setting, seed = f.stem.split("__")
        js = pd.read_json(f.with_suffix(".json"), typ="series")
        r = {"file": f.name, "emb": emb, "method": method, "setting": setting, "seed": int(seed[1:]), "seconds": js["seconds"]}
        r.update(layout_metrics(emb, np.load(f)))
        rows.append(r); print(f.name, {k: round(v, 3) for k, v in r.items() if isinstance(v, float)}, flush=True)
        pd.DataFrame(rows).to_csv(res, sep="\t", index=False)
    pd.DataFrame({e: hi(e)["lab"] for e in ["esm2", "esmcz"]}).to_csv(D / "results" / "input_space.tsv", sep="\t")
    print("METRICS DONE")
