"""Why do abhydrolase, metallo-phosphatase and betalactamase overlap in the ESM C L30 map but not in ESM-2?

Same 65,769 L30 core sequences, two models (ESM C 600M: work/out; ESM-2 150M: crossed/out_esm2_l30).
  1. embedding-space 15-NN confusion: for each domain, which domains its neighbours belong to
  2. linear probe (logistic regression, 5-fold CV, balanced accuracy) on the 3 domains: is fold
     information present even where distances don't show it?
  3. what the top principal components track: |Spearman| with length, aa composition, source
  4. 15-NN purity after removing the top k PCs / after per-dimension z-scoring
Outputs results/overlap_*.tsv
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_score, StratifiedKFold
from sklearn.neighbors import NearestNeighbors
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

D = Path(__file__).resolve().parent
RES = D / "results"
RNG = np.random.default_rng(0)
TRIO = ["abhydrolase", "betalactamase", "metallo-phosphatase"]

meta = pd.read_csv(D / "work/meta.tsv", sep="\t")
idx = pd.read_csv(D / "work/out/index.tsv", sep="\t", dtype=str)
l30 = idx.rename(columns={"method": "domain"})[["id", "domain"]].merge(meta, on=["id", "domain"], how="left",
                                                                      validate="one_to_one")
XC = np.concatenate([np.load(f) for f in sorted((D / "work/out").glob("emb_*.npy"))]).astype(np.float32)
z = np.load(D / "crossed/out_esm2_l30/l30_esm2.npz")
o = np.argsort(z["family_ids"]); X2 = z["embeddings"][o].astype(np.float32)
assert len(XC) == len(X2) == len(l30)

seqs = {}
name = None
for line in open(D / "work/inputs.faa"):
    line = line.rstrip()
    if line.startswith(">"):
        name = line[1:].split("|", 1)[1]; seqs[name] = []
    else:
        seqs[name].append(line)
seq = l30.id.map(lambda i: "".join(seqs[i]))
AA = "ACDEFGHIKLMNPQRSTVWY"
comp = pd.DataFrame({a: seq.str.count(a) / seq.str.len() for a in AA})
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9,
          F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
feat = pd.DataFrame({"length": l30.length, "is_logan": (l30.source == "logan").astype(int),
                     "hydropathy": sum(comp[a] * KD[a] for a in AA),
                     "charged_DEKR": comp[list("DEKR")].sum(1), "G+P": comp[list("GP")].sum(1)})
lab = l30.domain.to_numpy()


def knn(X, k=15):
    return NearestNeighbors(n_neighbors=k + 1, n_jobs=32).fit(X).kneighbors(X, return_distance=False)[:, 1:]


def purity(nn):
    same = (lab[nn] == lab[:, None]).mean(1)
    return pd.Series(same).groupby(lab).mean()


out = {}
for model, X in [("ESM C 600M", XC), ("ESM-2 150M", X2)]:
    nn = knn(X)
    # 1. confusion for the trio
    rows = []
    for d in TRIO:
        k = lab == d
        c = pd.Series(lab[nn[k]].ravel()).value_counts(normalize=True)
        rows.append(c.rename(d))
    conf = pd.DataFrame(rows).fillna(0)
    conf = conf[[c for c in TRIO] + [c for c in conf.columns if c not in TRIO]].iloc[:, :6]
    conf.to_csv(RES / f"overlap_confusion_{model.split()[0]}.tsv", sep="\t")
    print(f"\n== {model}: share of each domain's 15 nearest neighbours, by neighbour domain\n{conf.round(3).to_string()}")

    # 2. linear probe on the trio, class-balanced
    k = np.isin(lab, TRIO)
    probe = make_pipeline(StandardScaler(), LogisticRegression(max_iter=3000, class_weight="balanced"))
    acc = cross_val_score(probe, X[k], lab[k], cv=StratifiedKFold(5, shuffle=True, random_state=0),
                          scoring="balanced_accuracy", n_jobs=5)
    knn_bal = purity(nn).loc[TRIO].mean()

    # 3. top PCs vs nuisance features
    pca = PCA(n_components=10, random_state=0).fit(X)
    P = pca.transform(X)
    corr = pd.DataFrame({f"PC{i+1} ({pca.explained_variance_ratio_[i]:.1%})":
                         {f: abs(spearmanr(P[:, i], feat[f]).statistic) for f in feat} for i in range(5)})
    corr.to_csv(RES / f"overlap_pc_correlates_{model.split()[0]}.tsv", sep="\t")
    print(f"\n{model}: |Spearman| of top PCs with sequence properties\n{corr.round(2).to_string()}")
    # fold signal per PC: eta^2 of domain on each PC (share of PC variance explained by domain)
    eta = [pd.Series(P[:, i]).groupby(lab).transform("mean").var() / P[:, i].var() for i in range(5)]
    print("  share of each PC's variance explained by domain:", [round(e, 2) for e in eta])

    # 4. purity after removing top-k PCs, and after z-scoring dims
    res = {"15-NN purity, trio mean (raw)": knn_bal, "linear probe balanced acc, trio": acc.mean()}
    full = PCA(random_state=0).fit(X)
    Xc = X - X.mean(0)
    for kk in (1, 3, 5):
        V = full.components_[:kk]
        Xr = Xc - (Xc @ V.T) @ V
        res[f"15-NN purity, trio mean, top {kk} PCs removed"] = purity(knn(Xr)).loc[TRIO].mean()
    Xz = (X - X.mean(0)) / (X.std(0) + 1e-6)
    res["15-NN purity, trio mean, z-scored dims"] = purity(knn(Xz)).loc[TRIO].mean()
    out[model] = res

s = pd.DataFrame(out)
s.to_csv(RES / "overlap_summary.tsv", sep="\t")
print("\n", s.round(3).to_string())
print("\nlength by domain (median aa):", l30.groupby("domain").length.median().loc[TRIO].to_dict())
print("DONE")
