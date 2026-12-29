import numpy as np
from scipy.spatial import Delaunay
rng=np.random.default_rng(1);n=400;P=rng.random((n,3));sh=np.array([(a,b,c) for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1)]);Q=np.concatenate([P+s for s in sh]);id=np.tile(np.arange(n),27);off=np.repeat(sh,n,0)
T=Delaunay(Q).simplices;c=Q[T].mean(1);T=T[((c>=0)&(c<1)).all(1)]
E=set()
import itertools
for t in T:
    for a,b in itertools.combinations(t,2):
        i,j=id[a],id[b];d=tuple(off[b]-off[a]);E.add((i,j,d) if i<j else (j,i,tuple(-x for x in d)))
th=np.arccos(1/3);print('points',n,'tets',len(T),'per point %.3f'%(len(T)/n),'edges',len(E),'N+T',n+len(T),'| total missing angle per point: refill %.3f'%((2*np.pi*(n+len(T))-6*th*len(T))/n),'| per ADDED point: refill about %.2f, split %.2f'%(2*np.pi-(6*th-2*np.pi)*6.768,2*np.pi-(6*th-2*np.pi)*3))
