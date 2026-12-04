import os, re
F="/watson/rnalab/tquigley/petadex.v260701/s3/6_logan_search_qc/petadex-logan.v260701.proteins.fastaa"
num=re.compile(rb"^>LG(\d+)\|"); size=os.path.getsize(F); fh=open(F,"rb")
vals=[]
for k in range(3000):
    off=size*k//3000; fh.seek(off); fh.readline() if off else None
    for _ in range(4):
        l=fh.readline(); m=num.match(l)
        if m: vals.append((off,int(m.group(1)))); break
dec=[(i,vals[i-1][1],vals[i][1]) for i in range(1,len(vals)) if vals[i][1]<vals[i-1][1]]
print("samples",len(vals),"descents",len(dec)); print(dec[:10])
import itertools
print("first/last", vals[0], vals[-1])
