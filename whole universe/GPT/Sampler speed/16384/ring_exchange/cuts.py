from caps import *
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow,breadth_first_order,shortest_path
def checks(F,L,I):
    W=set().union(*F)
    edges=Counter(e for f in F for e in pairs(sorted(f),2))
    if set(edges.values())!={2} or len(W)-len(edges)+len(F)!=2:return False
    for v in W:
        A=defaultdict(set)
        for f in F:
            if v in f:
                a,b=f-{v};A[a].add(b);A[b].add(a)
        seen={a};Q=[a]
        for z in Q:
            for t in A[z]-seen:seen.add(t);Q.append(t)
        if len(seen)!=len(A):return False
    B=defaultdict(set)
    for a,b in edges:B[a].add(b);B[b].add(a)
    seen={a};Q=[a]
    for z in Q:
        for t in B[z]-seen:seen.add(t);Q.append(t)
    if seen!=W:return False
    sets=[set(),set()]
    for i,r in enumerate(L):
        for k in (2,3):sets[int(i in I)].update(frozenset(e) for e in pairs(r&W,k))
    return all(any(p<=f for f in F) for p in sets[0]&sets[1])
def getcuts(A,d,S,x,n=32):
 L,W,C,G=side(A,d,S,x);M=len(L)
 faces=list(W);p,q=np.array(list(W.values())).T
 costs=np.array([1 if any(d[x,v] for v in f) else 10000 for f in faces],dtype=np.int32)
 rows=np.r_[p,q];cols=np.r_[q,p];vals=np.r_[costs,costs]
 H=csr_matrix((vals,(rows,cols)),shape=(M,M))
 sel=np.random.default_rng(221).choice(M,size=n,replace=False)
 dist=shortest_path(H,indices=sel,unweighted=True)
 seen=set()
 for j,h in enumerate(sel):
    k=dist[j,sel].argmax()
    z=dist[j]-dist[k]
    for frac in (0.05,0.13,0.22,0.29):
        ia=z.argsort()[:int(frac*M)];ib=z.argsort()[-len(ia):]
        lo=np.full(len(ia),M);hi=lo+1
        B=csr_matrix((np.r_[vals,lo*100,lo*100],(np.r_[rows,lo,ib],np.r_[cols,ia,hi])),shape=(M+2,M+2))
        y=maximum_flow(B,M,M+1)
        if y.flow_value>220:continue
        ii=breadth_first_order(B-y.flow,M,return_predecessors=False);u=np.zeros(M,bool);u[ii[ii<M]]=1
        if u.sum()>M//2:u=~u
        if u.tobytes() in seen:continue
        seen.add(u.tobytes())
        F={faces[i] for i in np.where(u[p]!=u[q])[0]}
        assert len(F)==y.flow_value
        I=set(np.where(u)[0].tolist())
        if checks(F,L,I):yield len(F),len(I),I,L,F
if __name__=='__main__':
 for t in times[:2]:
    raw,A,d,S,D=load(t);x=max(D,key=D.get)
    L=list(getcuts(A,d,S,x))
    print(t,len(L),sorted([r[:2] for r in L if r[1]-r[0]>.1*D[x]])[:15],sorted([(r[1]-r[0],r[0]) for r in L],reverse=True)[:5],flush=True)
