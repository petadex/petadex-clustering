"""Is the fold overlap in the L30 maps caused by the HMM step (6_logan_search_qc 2.3-2.4)?

The pipeline labels an ORF with the component of its DIAMONDx hit and searches it ONLY against that
component's HMMs (e < 1e-5, catalytic positions occupied). Here every L30 centroid core is scored
against ALL 53 PETadex HMMs (work/hmmcheck/all53.domtbl, hmmsearch -E 10), so we can ask:
  - does the best-scoring HMM belong to the labelled fold / labelled component?
  - how much of its own HMM does each core cover (partial cores)?
and whether the points that sit inside another fold's region in the embeddings ("misplaced": the
majority of their 15 nearest neighbours carry another fold label) are the HMM-unsupported ones.
Outputs results/hmm_check_*.tsv
"""
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors

D = Path(__file__).resolve().parent
RES = D / "results"
CD = dict(l.split() for l in open(Path.home() / "petadex-clustering/run2/component_domain.tsv") if l.strip())
base = lambda c: c.split("-")[0]

# ---- labels, pipeline e-values (centroid headers: ID|comp|evalue|start|end|comp)
meta = pd.read_csv(D / "work/meta.tsv", sep="\t")
ev = {}
for f in (Path.home() / "petadex-clustering/run2/L30/reps").glob("*/*.fa"):
    for line in open(f):
        if line.startswith(">"):
            p = line[1:].strip().split("|"); ev[p[0]] = float(p[2])
meta["pipeline_evalue"] = meta.id.map(ev)

# ---- all-HMM scores
hmm_len, best = {}, defaultdict(dict)        # best[id][hmm] = (seq score, best-domain hmm coverage)
for line in open(D / "work/hmmcheck/all53.domtbl"):
    if line.startswith("#"):
        continue
    t = line.split()
    tid, hmm = t[0].split("__", 1)[1], t[3].replace("plasticome.component_", "")
    qlen, seqscore, hfrom, hto = int(t[5]), float(t[7]), int(t[15]), int(t[16])
    hmm_len[hmm] = qlen
    cov = (hto - hfrom + 1) / qlen
    prev = best[tid].get(hmm)
    if prev is None or cov > prev[1]:
        best[tid][hmm] = (seqscore, max(cov, prev[1] if prev else 0))
rows = []
for r in meta.itertuples():
    s = best.get(r.id, {})
    own = {h: v for h, v in s.items() if h == r.component or base(h) == base(r.component)}
    other_fold = {h: v for h, v in s.items() if CD[base(h)] != r.domain}
    top = max(s.items(), key=lambda kv: kv[1][0]) if s else (None, (np.nan, np.nan))
    own_top = max(own.items(), key=lambda kv: kv[1][0]) if own else (None, (np.nan, np.nan))
    oth_top = max(other_fold.items(), key=lambda kv: kv[1][0]) if other_fold else (None, (0.0, np.nan))
    rows.append(dict(id=r.id, top_hmm=top[0], top_fold=CD[base(top[0])] if top[0] else None,
                     own_score=own_top[1][0], own_cov=own_top[1][1], other_fold_score=oth_top[1][0],
                     other_fold_hmm=oth_top[0]))
h = meta.merge(pd.DataFrame(rows), on="id", how="left")
h["fold_agrees"] = h.top_fold == h.domain
h["no_hit"] = h.top_hmm.isna()
h["comp_agrees"] = h.top_hmm.map(lambda x: base(x) if isinstance(x, str) else None) == h.component.map(base)
h["margin_bits"] = h.own_score - h.other_fold_score          # >0: own fold wins

# ---- misplaced in each embedding
idx = pd.read_csv(D / "work/out/index.tsv", sep="\t", dtype=str)
order = idx.rename(columns={"method": "domain"})[["id"]]
XC = np.concatenate([np.load(f) for f in sorted((D / "work/out").glob("emb_*.npy"))]).astype(np.float32)
z = np.load(D / "crossed/out_esm2_l30/l30_esm2.npz"); X2 = z["embeddings"][np.argsort(z["family_ids"])].astype(np.float32)
h = order.merge(h, on="id", how="left", validate="one_to_one")
lab = h.domain.to_numpy()
for name, X in [("esmc", XC), ("esm2", X2)]:
    nn = NearestNeighbors(n_neighbors=16, n_jobs=32).fit(X).kneighbors(X, return_distance=False)[:, 1:]
    h[f"{name}_same_frac"] = (lab[nn] == lab[:, None]).mean(1)
    h[f"{name}_misplaced"] = h[f"{name}_same_frac"] < 0.5
h.to_parquet(RES / "hmm_check_per_centroid.parquet")

pd.set_option("display.width", 220)
def summary(g):
    return pd.Series({"n": len(g), "no HMM hit at all %": 100 * g.no_hit.mean(), "best HMM in other fold %": 100 * (~g.fold_agrees & ~g.no_hit).mean(),
                      "best HMM other component %": 100 * (~g.comp_agrees & ~g.no_hit).mean(),
                      "median own-vs-other-fold margin (bits)": g.margin_bits.median(),
                      "own HMM coverage <0.6 %": 100 * (g.own_cov < 0.6).mean(),
                      "median own HMM coverage": g.own_cov.median(),
                      "pipeline e-value >1e-10 %": 100 * (g.pipeline_evalue > 1e-10).mean(),
                      "median core length": g.length.median()})
out = {}
out["all centroids"] = summary(h)
for name in ("esmc", "esm2"):
    out[f"{name}: misplaced"] = summary(h[h[f"{name}_misplaced"]])
    out[f"{name}: well placed"] = summary(h[~h[f"{name}_misplaced"]])
t = pd.DataFrame(out).T.round(2)
t.to_csv(RES / "hmm_check_summary.tsv", sep="\t")
print(t.to_string())

trio = ["abhydrolase", "betalactamase", "metallo-phosphatase", "sgnh-hydrolase", "amidase-signature", "d-ala-esterase"]
per = h[h.domain.isin(trio)].groupby("domain").apply(lambda g: pd.Series({
    "n": len(g), "esmc misplaced %": 100 * g.esmc_misplaced.mean(), "esm2 misplaced %": 100 * g.esm2_misplaced.mean(),
    "no HMM hit %": 100 * g.no_hit.mean(), "best HMM other fold %": 100 * (~g.fold_agrees & ~g.no_hit).mean(),
    "misplaced(esmc) AND HMM other fold %": 100 * (g.esmc_misplaced & ~g.fold_agrees & ~g.no_hit).mean()})).round(2)
per.to_csv(RES / "hmm_check_by_domain.tsv", sep="\t")
print("\n", per.to_string())
mis = h[~h.fold_agrees & ~h.no_hit]
print("\nlabel -> best-HMM fold, for centroids whose best HMM is another fold:")
print(pd.crosstab(mis.domain, mis.top_fold).to_string())
