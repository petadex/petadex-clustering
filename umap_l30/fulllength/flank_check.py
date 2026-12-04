import numpy as np, pandas as pd
from pathlib import Path
from sklearn.neighbors import NearestNeighbors
D=Path("."); F=D/"fulllength"
meta=pd.read_csv("work/meta.tsv",sep="\t"); chk=pd.read_csv(F/"full_length_check.tsv",sep="\t")
def load(d):
    idx=pd.read_csv(d/"index.tsv",sep="\t",dtype=str); X=np.concatenate([np.load(f) for f in sorted(d.glob("emb_*.npy"))]).astype(np.float32); return idx.id.to_numpy(),X
fid,XF=load(F/"out"); cid,XC=load(D/"work/out")
pos=pd.Series(np.arange(len(cid)),index=cid); XC=XC[pos.loc[fid].to_numpy()]
df=pd.DataFrame({"id":fid}).merge(meta,on="id").merge(chk[["id","full_len","core_start","core_end"]],on="id")
df["flank"]=1-df.length/df.full_len; df["nterm_ext"]=df.core_start-1
lab=df.domain.to_numpy()
for nm,X in [("full",XF),("core",XC)]:
    nn=NearestNeighbors(n_neighbors=16,n_jobs=32).fit(X).kneighbors(X,return_distance=False)[:,1:]
    df[nm+"_mis"]=(lab[nn]==lab[:,None]).mean(1)<0.5
hyd=df[df.domain.isin(["betalactamase","metallo-phosphatase","sgnh-hydrolase","amidase-signature","d-ala-esterase"])].copy()
hyd["flank_bin"]=pd.cut(hyd.flank,[-.01,.1,.25,.5,1],labels=["<10%","10-25%","25-50%",">50%"])
g=lambda c: hyd.groupby(c,observed=True).agg(n=("id","size"),core_mis=("core_mis","mean"),full_mis=("full_mis","mean"),median_flank=("flank","median"))
pd.set_option("display.width",200)
print("5 small hydrolase-like folds (excl. abhydrolase), misplaced share:"); print(g("source").round(3).to_string()); print(); print(g("flank_bin").round(3).to_string())
print("\nmedian non-core fraction: logan",df[df.source=="logan"].flank.median().round(3),"nr",df[df.source=="nr"].flank.median().round(3),
      "| median N-terminal extension aa: logan",df[df.source=="logan"].nterm_ext.median(),"nr",df[df.source=="nr"].nterm_ext.median())
