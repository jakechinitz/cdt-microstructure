"""Compact exact 40->50 enumeration. Partition by CRC, compare complete codes within partitions."""
from pathlib import Path
import os,sys,time,struct,zlib,gzip
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import numpy as np
from numba import njit
here=Path(__file__).resolve().parent
where=(here/'../Native network independent review 2026-12-24/capacity/screen11').resolve()
os.chdir(where);sys.path.insert(0,str(where))
import generate as g
from fast import quick
os.chdir(here)
root=here/'fifth_tables'
# precompute the old-frame part of the splice
turns=np.array([[g.join(g.seed,k)[k,1] for k in range(4)]])[0]
u,b,h=g.R[0]
splice=np.array([[g.P.index(tuple(g.G[r,g.I[x,g.G[h]]])) for r in range(12)] for x in turns])
@njit(nogil=True)
def enumerate_one(a):
    L=len(a);n=L//4+5
    assert n<=25
    t=np.empty((L+20,2),np.int64)
    t[:L]=a;t[L:]=g.seed;t[L:,0]+=n-5
    out=[];mask=np.empty((L+20,2),np.int64)
    for f in range(L):
        t[f,0]=n-5+b;t[f,1]=turns[f%4]
        t[L+u,0]=a[f,0];t[L+u,1]=splice[f%4,a[f,1]]
        v,e,nv,ne=g.base(t,-1,-1)
        assert ne==4*n+14 and g.valid(v)
        ids=np.full(len(e),-1,np.int64);k=0
        for l in range(len(t)):
            mask[l,0]=0;mask[l,1]=0
            for w in range(6):
                x=g.find(e,12*(l//4)+g.E[l%4,0,w,0])
                if ids[x]<0:ids[x]=k;k+=1
                mask[l,ids[x]//64]|=1<<(ids[x]%64)
        for l in range(L):
            if l==f:continue
            i=t[l,0];p=t[l,1]
            for r in range(L,L+20):
                if ((mask[l,0]&mask[r,0])|(mask[l,1]&mask[r,1]))==0:continue
                j=t[r,0];q=t[r,1]
                if i==j:continue
                ok=True
                for w in range(4):
                    if t[4*(l//4)+w,0]==j or t[4*(r//4)+w,0]==i:ok=False;break
                if not ok or not g.arc(v,e,l,r):continue
                v0,e0,n0,m0=g.base(t,l,r)
                for x in g.turn[l%4,g.G[q,r%4]]:
                    for y in g.turn[r%4,g.G[p,l%4]]:
                        et=e0.copy()
                        mm=m0-g.attach(et,12,l//4,n+j,g.E[l%4,x])-g.attach(et,12,r//4,n+i,g.E[r%4,y])
                        if mm!=4*n+10:continue
                        vt=v0.copy()
                        nn=n0-g.attach(vt,10,l//4,n+j,g.V[l%4,x])-g.attach(vt,10,r//4,n+i,g.V[r%4,y])
                        if mm-nn!=2*n or not g.arc(vt,et,l,r) or not g.valid(vt):continue
                        t[l,0]=j;t[l,1]=x;t[r,0]=i;t[r,1]=y
                        code,aut=quick(t)
                        out.append((code,aut))
                        t[l,0]=i;t[l,1]=p;t[r,0]=j;t[r,1]=q
        t[f]=a[f]
    return out
def run(a):
    return Counter((key.tobytes(),aut) for key,aut in enumerate_one(a))
if __name__=='__main__':
    T=time.perf_counter()
    d=np.load(where/'energy/active/base.npz')
    W=d['W']; reps=np.load('native_40.npz')['W'].astype(np.int64)
    rows=np.loadtxt('native_third.csv',skiprows=1,delimiter=',',dtype=int)
    lut=[(quick(s)[0].tobytes(),quick(s)[1]) for s in reps]
    for i in np.unique(rows[:,0]):
        c=run(W[i-20].astype(np.int64))
        assert c==Counter({lut[j]:n for x,j,n,aut in rows if x==i})
    print('third step reference exact',time.perf_counter()-T,flush=True)
    root.mkdir(exist_ok=True)
    # gzip level 1 for the local tables
    files=[gzip.open(root/('%02d.gz'%j),'xb',compresslevel=1) for j in range(32)]
    try:
        start=time.perf_counter();total=0;edges=0
        with ThreadPoolExecutor(max_workers=3) as pool:
            for startidx in range(0,len(reps),60):
                chunks=[bytearray() for _ in files]
                for i,c in enumerate(pool.map(run,reps[startidx:startidx+60]),startidx):
                    for (k,aut),count in c.items():
                        assert len(k)==400
                        chunks[zlib.crc32(k)%32].extend(struct.pack('<HHH',i,aut,count)+k)
                    total+=sum(c.values());edges+=len(c)
                for f,chunk in zip(files,chunks):f.write(chunk)
                if not startidx%300 or i+1==len(reps):print(i+1,total,edges,round(time.perf_counter()-start,2),flush=True)
    finally:
        for f in files:f.close()
    (root/'complete.txt').write_text(str((i+1,total,edges)))
