"""Generate an open region from present roles. Exact orbit reduction of single edits."""
from itertools import permutations
import numpy as np
from numba import njit
from pathlib import Path
from scipy import sparse as sp
from collections import Counter
# Two exterior roles A0 and B1 have free ports wanting B1 and A0 respectively.
# Active sites can occupy any of the ten roles once inside the working region.
# A new A0--B1 internal link would block both possible contacts, leaving
# the entire region disconnected. It cannot be in this connected sector.
roles=[(a,b) for a in range(5) for b in range(5) if a!=b and (a,b)!=(0,1)]
bonds=[(a,5+b) for a,b in roles]+[(0,10),(6,11)]
K=len(bonds)
N=1<<K
@njit
def discover(bits,cap):
    free=np.full(N,-1,np.int8)
    nodes=np.zeros(N,np.int32)
    q=np.zeros(N,np.int32)
    free[0]=2;nodes[0]=3072
    end=1;pos=0
    while pos<end:
        x=q[pos];pos+=1
        for j in range(len(bits)):
            if x>>j&1:continue
            if not nodes[x]&bits[j]:continue
            z=x|(1<<j)
            if free[z]>=0:continue
            h=free[x]+(2 if (bits[j]&~nodes[x]) else -2)
            if h>cap:continue
            nodes[z]=nodes[x]|bits[j];free[z]=h;q[end]=z;end+=1
    return free,nodes
def action():
    for flip in [0,1]:
        for tail in permutations([2,3,4]):
            c=[flip,1-flip,*tail]
            yield [roles.index((c[b],c[a]) if flip else (c[a],c[b])) for a,b in roles]+[19+flip,20-flip]
def lift(p):
    w=[0]
    for j in p:w.extend([x+(1<<j) for x in w])
    return np.array(w,np.int32)
def build():
    bits=np.array([(1<<a)|(1<<b) for a,b in bonds],np.int32)
    H,n=discover(bits,50)
    code=np.full((2048,1024),N,np.int32)
    for a in action():np.minimum(code,lift(a[:10])[None,:]+lift(a[10:])[:,None],out=code)
    code=code.ravel()
    mass=np.bincount(code[H>=0],minlength=N)
    roots=np.flatnonzero(mass).astype(np.int32)
    lookup=np.full(N,-1,np.int32);lookup[roots]=np.arange(len(roots))
    group=lookup[code]
    assert np.array_equal(group>=0,H>=0)
    occ=np.bitwise_count(n[roots])-2
    lev=np.bitwise_count(roots)
    vacancies=H[roots]
    assert np.all(2+4*occ.astype(int)-2*lev==vacancies)
    ii=[];jj=[]
    for j in range(K):
        sel=(roots>>j&1)==0
        a=np.flatnonzero(sel).astype(np.int32);b=group[roots[sel]^(1<<j)]
        ok=b>=0
        assert np.array_equal(ok,(n[roots[sel]]&bits[j])>0)
        ii.append(a[ok]);jj.append(b[ok])
    i=np.concatenate(ii);j=np.concatenate(jj)
    mult=mass[roots]
    A=sp.csr_matrix((np.ones(len(i)),(i,j)),shape=(len(roots),)*2)
    A=A.tocoo()
    i,j=A.row,A.col
    x=A.data*np.sqrt(mult[i]/mult[j])
    assert np.allclose(x*x,np.rint(x*x))
    assert np.all((occ[j].astype(int)-occ[i])==((vacancies[j]-vacancies[i])>0))
    print('local masks',sum(mult),'orbit states',len(roots),'undirected orbit edges',len(i),'first level',Counter(lev.tolist()),flush=True)
    # Connected subsets can be assembled monotonically without ceiling.
    # For a ceiling, allow every connected vertex, even if unreachable
    # from the empty side without first coming from the full side.
    for cap in range(8,23,2):
        ok=(vacancies[i]<=cap)&(vacancies[j]<=cap)
        mat=sp.csr_matrix((x[ok],(i[ok],j[ok])),shape=A.shape)
        dist=sp.csgraph.shortest_path(mat,directed=False,unweighted=True,indices=0)
        print('cap',cap,'shortest empty to full',dist[-1],'from empty',np.isfinite(dist).sum(),flush=True)
    return dict(i=i,j=j,x=x,roots=roots,mult=mult,occ=occ,lev=lev,holes=vacancies)
if __name__=='__main__':
    a=build();fn=Path('live_masks.npz')
    if not fn.exists():
        with fn.open('xb') as f:np.savez_compressed(f,**a)
    else:
        with np.load(fn) as b:assert all(np.array_equal(a[k],b[k]) for k in a)
