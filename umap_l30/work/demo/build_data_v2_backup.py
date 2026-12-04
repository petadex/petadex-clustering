import json, pandas as pd
D='/watson/rnalab/dzhu/petadex-clustering/umap_l30'
c=pd.read_parquet(f'{D}/results/atlas_recipe_coords.parquet')      # ESM C, atlas recipe
e=pd.read_parquet(f'{D}/results/esm2_atlasrecipe_coords.parquet')  # ESM-2, atlas recipe
fl=pd.read_parquet(f'{D}/fulllength/results/umap_full_esmc_coords.parquet')[['id','x','y']].set_index('id').loc[c.id]  # ESM C, full length
zs=pd.read_parquet(f'{D}/results/esmc_zscored_coords.parquet')[['id','x','y']].set_index('id').loc[c.id]  # ESM C cores, z-scored
assert (c.id.values==e.id.values).all()
sz=pd.read_csv(f'{D}/work/demo/l30_sizes.tsv',sep='\t',names=['id','n60','n90'])
c=c.merge(sz,on='id',how='left',validate='one_to_one'); assert c.n60.notna().all()
order=c.domain.value_counts().index.tolist()
comps=sorted(c.component.unique()); src=['logan','nr','pazy']
r=lambda a:[round(float(v),3) for v in a]
out=dict(domains=order, counts=[int(c.domain.value_counts()[k]) for k in order], components=comps, sources=src,
  id=c.id.tolist(), d=c.domain.map({k:i for i,k in enumerate(order)}).tolist(),
  c=c.component.map({k:i for i,k in enumerate(comps)}).tolist(), s=c.source.map({k:i for i,k in enumerate(src)}).tolist(),
  len=c.length.astype(int).tolist(), n60=c.n60.astype(int).tolist(), n90=c.n90.astype(int).tolist(),
  esmc=[r(c.x),r(c.y)], esm2=[r(e.x),r(e.y)], full=[r(fl.x),r(fl.y)], zsc=[r(zs.x),r(zs.y)])
s=json.dumps(out,separators=(',',':')); open(f'{D}/work/demo/atlas_l30.json','w').write(s)
print(round(len(s)/1e6,2),'MB', len(c), order, comps[:6])
