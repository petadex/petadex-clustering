"""Superfamily atlas tables for the RDS (v260701 Run 2, 30 % identity centroids).

Inputs (all read-only):
  umap_l30/work/meta.tsv                         65,769 L30 centroids: petadex_id, fold, source, component, core length
  manifold_compare/coords/esm2__umap__nn15__s42.npy, esm2__tsne__perp30__s42.npy  (rows = manifold_compare/work/labels.tsv)
  run2/products/hierarchy_run2.parquet           per-core c90/c60/c30 membership -> member counts
  petadex-metadata-v260701/data/t2/id_organism.parquet   organism / lineage for NR and PAZy ids
  plasticome-cath-assignment/v1-reference/plasticome.v2 - plasticome_centroids_final.tsv   component -> CATH code + name
Outputs (TSV, loaded with \\copy): out/superfamily_atlas_layouts.tsv, out/superfamily_atlas_coordinates.tsv,
  out/superfamily_atlas_metadata.tsv
"""
from collections import Counter
from pathlib import Path
import duckdb, numpy as np, pandas as pd

H = Path.home(); O = Path(__file__).resolve().parent / "out"; O.mkdir(exist_ok=True)
meta = pd.read_csv(H / "petadex-clustering/umap_l30/work/meta.tsv", sep="\t")
lab = pd.read_csv(H / "petadex-clustering/manifold_compare/work/labels.tsv", sep="\t")
assert set(meta.id) == set(lab.id) and len(meta) == 65769

# ---- coordinates (row order of labels.tsv)
coords = []
for layout, f in [("umap", "esm2__umap__nn15__s42.npy"), ("tsne", "esm2__tsne__perp30__s42.npy")]:
    Y = np.load(H / "petadex-clustering/manifold_compare/coords" / f)
    assert Y.shape == (65769, 2) and np.isfinite(Y).all()
    coords.append(pd.DataFrame({"superfamily_id": lab.id, "layout": layout, "x": Y[:, 0].round(5), "y": Y[:, 1].round(5)}))
pd.concat(coords).to_csv(O / "superfamily_atlas_coordinates.tsv", sep="\t", index=False, header=False)

layouts = pd.DataFrame([
    ("umap", "UMAP", "ESM-2 t30 150M (esm2_t30_150M_UR50D), layer 30, mean-pooled over catalytic-core residues",
     "umap-learn 0.5.12: n_neighbors=15, min_dist=0.1, metric=euclidean, random_state=42"),
    ("tsne", "t-SNE", "ESM-2 t30 150M (esm2_t30_150M_UR50D), layer 30, mean-pooled over catalytic-core residues",
     "openTSNE 1.0.4: perplexity=30, initialization=pca, random_state=42"),
], columns=["layout", "label", "embedding", "parameters"])
layouts["date_computed"] = "2026-11-07"; layouts["date_clustered"] = "2026-11-04"
layouts.to_csv(O / "superfamily_atlas_layouts.tsv", sep="\t", index=False, header=False)

# ---- member counts per superfamily (c30 centroid petadex_id)
con = duckdb.connect(); con.execute("set threads=32; set memory_limit='64GB'")
cnt = con.execute(f"""select split_part(c30,'|',1) superfamily_id, count(*) n_sequences,
       count(distinct c60) n_families, count(distinct c90) n_enzyme_clusters
  from '{H}/petadex-clustering/run2/products/hierarchy_run2.parquet' group by 1""").df()

# ---- CATH code + name per fold (from the team's plasticome v2 sheet; the code shared by the fold's components)
fold_of = meta.assign(base=meta.component.str[:4]).groupby("base").domain.first()
s = pd.read_csv(H / "plasticome-cath-assignment/v1-reference/plasticome.v2 - plasticome_centroids_final.tsv", sep="\t", dtype=str)
s = s[s.CATH.notna() & (s.CATH != "NA")]; s["fold"] = s.component.map(fold_of)
cath = {}
for fold, g in s.dropna(subset=["fold"]).groupby("fold"):
    c, names = Counter(), {}
    for code, dom in zip(g.CATH, g.domain.fillna("")):
        cs, ds = code.split(";"), dom.split(";")
        c.update(set(cs))
        for x, d in zip(cs, ds + [""] * len(cs)):
            names.setdefault(x, Counter())[d.strip()] += 1
    top = c.most_common(1)[0][0]
    assert c[top] == len(g), (fold, c)               # the code is on every component row of the fold
    cath[fold] = (top, names[top].most_common(1)[0][0])

# ---- organism / lineage for NR and PAZy centroids
org = con.execute(f"""select petadex_id, species_mode_name, lca_name, superkingdom, phylum, class, "order", family, genus
  from '{H}/petadex-metadata-v260701/data/t2/id_organism.parquet'
  where petadex_id in (select unnest(?::varchar[]))""", [meta.id[meta.source != "logan"].tolist()]).df()
lin = org[["superkingdom", "phylum", "class", "order", "family", "genus"]]
org["taxonomy"] = lin.apply(lambda r: "; ".join(v for v in r if isinstance(v, str) and v), axis=1).replace("", None)
org["organism"] = org.species_mode_name.fillna(org.lca_name)

m = meta.rename(columns={"id": "superfamily_id", "domain": "cath_fold", "length": "core_length"})
m["cath_domain"] = m.cath_fold.map(lambda f: cath.get(f, (None, None))[0])
m["domain_name"] = m.cath_fold.map(lambda f: cath.get(f, (None, None))[1])
m = m.merge(cnt, on="superfamily_id", how="left", validate="one_to_one").merge(
    org[["petadex_id", "organism", "taxonomy"]], left_on="superfamily_id", right_on="petadex_id", how="left").drop(columns="petadex_id")
assert m.n_sequences.notna().all(), m[m.n_sequences.isna()].head()
m["date_clustered"] = "2026-11-04"
cols = ["superfamily_id", "source", "cath_fold", "cath_domain", "domain_name", "component", "core_length",
        "n_sequences", "n_families", "n_enzyme_clusters", "organism", "taxonomy", "date_clustered"]
for c in ["n_sequences", "n_families", "n_enzyme_clusters", "core_length"]:
    m[c] = m[c].astype("int64")
m[cols].to_csv(O / "superfamily_atlas_metadata.tsv", sep="\t", index=False, header=False, na_rep="\\N")
print("cath per fold:", cath)
print("n_sequences total", int(m.n_sequences.sum()), "| organism filled", int(m.organism.notna().sum()), "of", int((m.source != 'logan').sum()), "non-Logan")
print(m[cols].describe(include="all").T[["count", "unique", "top", "mean", "min", "max"]].to_string())
