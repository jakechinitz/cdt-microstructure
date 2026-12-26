"""Measure point crowding and exact largest 2-edge separation on canonical outputs, with coherent weight."""
from fifth_reduce import earlier,root,here
from pathlib import Path
from numba import njit
import os,sys,numpy as np,gzip,struct,csv
where=(here/'../Native network independent review 2026-12-24/capacity/screen11').resolve()
os.chdir(where);sys.path.insert(0,str(where))
import generate as g
from fast import quick
from cage import M
os.chdir(here)
MM=np.array(M,dtype=np.int64)
@njit
def measure(zz,X):
    n=zz.shape[1]//4; out=np.zeros((len(zz),2),np.int64)
    for index in range(len(zz)):
        k=zz[index]
        # Canonical BFS numbering. The edge that first discovers b is the tree edge of b.
        pred=np.full(n,-1,np.int64);pred[0]=0
        chord=n
        paths=np.zeros(2*n+1,np.int64)
        bits=np.zeros(2*n+1,np.int64)
        vt=np.arange(10*n)
        for a in range(n):
            bits[a]=1<<a
            for r in range(4):
                z=k[4*a+r]
                b=z>>8
                if a>b:continue
                if pred[b]<0:pred[b]=a
                else:
                    val=1<<(chord-n);paths[chord]=val;paths[a]^=val;paths[b]^=val;chord+=1
                q=(z>>(6-2*r))&3
                assert k[4*b+q]>>8==a
                for i in range(4):
                    if i==r:continue
                    w=(z>>(6-2*i))&3
                    x=g.find(vt,10*a+i);y=g.find(vt,10*b+MM[q,w]);vt[x]=y
                    x=g.find(vt,10*a+MM[r,i]);y=g.find(vt,10*b+w);vt[x]=y
        assert chord==2*n+1
        pop=np.zeros(10*n,np.int64)
        for i in range(10*n):pop[g.find(vt,i)]+=1
        assert np.count_nonzero(pop)==n+X[index]
        out[index,0]=pop.max()
        for b in range(n-1,0,-1):
            paths[pred[b]]^=paths[b];bits[pred[b]]|=bits[b]
        # Equal rows in a cycle basis characterize a 2-edge cut in a bridgeless graph.
        # The separating vertex set is the symmetric difference of tree subtrees.
        best=0
        for a in range(1,n):
            assert paths[a]!=0
            for b in range(a+1,chord):
                if paths[a]!=paths[b]:continue
                v=bits[a]^bits[b];s=0
                while v:v&=v-1;s+=1
                best=max(best,min(s,n-s))
        out[index,1]=best
    return out
