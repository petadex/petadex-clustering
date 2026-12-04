"""Data + page for the superfamily atlas demo. Views = every 2-D layout we have for the 65,769 L30 centroids:
ESM C (UMAP, cores + full length) from umap_l30, and all 18 seed-42 layouts from manifold_compare (ESM-2 cores,
ESM C z-scored). Each view is centred on its median and scaled so its 1-99 % span matches the ESM C UMAP, then
packed as int16 (base64). Writes atlas_l30.json and superfamily_atlas.html (template.html with __DATA__ filled)."""
import base64, json
import numpy as np, pandas as pd
D = '/watson/rnalab/dzhu/petadex-clustering/umap_l30'
M = '/watson/rnalab/dzhu/petadex-clustering/manifold_compare'
c = pd.read_parquet(f'{D}/results/atlas_recipe_coords.parquet')                 # ESM C, atlas recipe (row order of the demo)
fl = pd.read_parquet(f'{D}/fulllength/results/umap_full_esmc_coords.parquet')[['id', 'x', 'y']].set_index('id').loc[c.id]
sz = pd.read_csv(f'{D}/work/demo/l30_sizes.tsv', sep='\t', names=['id', 'n60', 'n90'])
c = c.merge(sz, on='id', how='left', validate='one_to_one'); assert c.n60.notna().all()
lab = pd.read_csv(f'{M}/work/labels.tsv', sep='\t')
rows = pd.Series(np.arange(len(lab)), index=lab.id).loc[c.id].to_numpy()       # manifold row -> demo row
met = pd.read_csv(f'{M}/results/metrics_runs.tsv', sep='\t')

EMB = {'esm2': 'ESM-2 150M · cores', 'esmcz': 'ESM C 600M · cores, z-scored'}
CFG = [('umap', 'nn15', 'UMAP (atlas settings)', 'UMAP n_neighbors 15, min_dist 0.1, euclidean'),
       ('umap', 'nn50', 'UMAP · n_neighbors 50', 'UMAP n_neighbors 50, min_dist 0.1, euclidean'),
       ('tsne', 'perp30', 't-SNE · perplexity 30', 't-SNE (openTSNE) perplexity 30, PCA init'),
       ('tsne', 'perp100', 't-SNE · perplexity 100', 't-SNE (openTSNE) perplexity 100, PCA init'),
       ('phate', 'knn5', 'PHATE · knn 5 (default)', 'PHATE knn 5, decay 40, t auto, 2,000 landmarks'),
       ('phate', 'knn15', 'PHATE · knn 15', 'PHATE knn 15, decay 40, t auto, 2,000 landmarks'),
       ('phate', 'knn30', 'PHATE · knn 30', 'PHATE knn 30, decay 40, t auto, 2,000 landmarks'),
       ('densmap', 'nn15', 'densMAP', 'densMAP (UMAP n_neighbors 15, min_dist 0.1, densmap=True)'),
       ('pacmap', 'default', 'PaCMAP', 'PaCMAP defaults (n_neighbors 10)'),
       ('trimap', 'default', 'TriMap', 'TriMap defaults'),
       ('pca', 'default', 'PCA', 'PCA, first 2 components')]

views, meta, groups = {}, {}, []
def add(key, xy, group, label, desc, m=None):
    xy = np.asarray(xy, dtype=np.float64)
    views[key] = xy; meta[key] = dict(group=group, label=label, desc=desc, **({} if m is None else m))

add('esmc-umap', c[['x', 'y']].to_numpy(), 'ESM C 600M · cores', 'UMAP (atlas settings)', 'ESM C 600M, catalytic cores, mean-pooled · UMAP n_neighbors 15, min_dist 0.1, euclidean, seed 42')
add('esmc-full-umap', fl[['x', 'y']].to_numpy(), 'ESM C 600M · full length', 'UMAP (atlas settings)', 'ESM C 600M, full-length proteins (127 over 2,046 aa cropped around the core), mean-pooled · UMAP n_neighbors 15, min_dist 0.1, euclidean, seed 42')
for e, en in EMB.items():
    for a, b, lbl, desc in CFG:
        f = f'{M}/coords/{e}__{a}__{b}__s{0 if a == "pca" else 42}.npy'
        try: Y = np.load(f)[rows]
        except FileNotFoundError: continue
        r = met[(met.emb == e) & (met.method == a) & (met.setting == b)]
        what = 'ESM-2 t30 150M (the atlas model), catalytic cores' if e == 'esm2' else 'ESM C 600M, catalytic cores, z-scored per dimension'
        add(f'{e}-{a}-{b}', Y, en, lbl, f'{what}, mean-pooled · {desc}' + ('' if a == 'pca' else ', seed 42'),
            dict(trust=round(float(r.trustworthiness.mean()), 3), disc=round(float(r.discreteness_ratio.mean()), 2)))

# common scale: 1-99 % span matched to the ESM C UMAP, centred on the median; pack int16
ref = views['esmc-umap']; span = lambda v: max(np.ptp(np.percentile(v, [1, 99], axis=0), axis=0))
target = span(ref); packed = {}
for k, v in views.items():
    v = (v - np.median(v, 0)) * (target / span(v))
    s = float(np.abs(v).max()) / 32000
    q = np.round(v / s).astype('<i2')                    # interleaved x0,y0,x1,y1,...
    packed[k] = dict(b=base64.b64encode(q.tobytes()).decode(), s=s)
order = c.domain.value_counts().index.tolist(); comps = sorted(c.component.unique()); src = ['logan', 'nr', 'pazy']
out = dict(domains=order, counts=[int(c.domain.value_counts()[k]) for k in order], components=comps, sources=src,
           id=c.id.tolist(), d=c.domain.map({k: i for i, k in enumerate(order)}).tolist(),
           c=c.component.map({k: i for i, k in enumerate(comps)}).tolist(), s=c.source.map({k: i for i, k in enumerate(src)}).tolist(),
           len=c.length.astype(int).tolist(), n60=c.n60.astype(int).tolist(), n90=c.n90.astype(int).tolist(),
           views=packed, vmeta=meta, vorder=list(views))
s = json.dumps(out, separators=(',', ':')); open(f'{D}/work/demo/atlas_l30.json', 'w').write(s)
html = open(f'{D}/work/demo/template.html').read(); assert html.count('__DATA__') == 1
open(f'{D}/work/demo/superfamily_atlas.html', 'w').write(html.replace('__DATA__', s))
print(round(len(s) / 1e6, 2), 'MB,', len(views), 'views')
