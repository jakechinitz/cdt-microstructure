"""Rebuild the projected constraints using the graph tables, never execute
producer scripts. Real per-web amplitudes in coordinates sqrt(weight)*psi.
"""
from size_kernel import base,quotient,bond,analyse,F
from geometry import rot,eliminate
from point_test import point
from fractions import Fraction as Q
from collections import Counter
import numpy as np
import pickle,pickletools,io
assert __debug__
folder=base/'the beginning'
def read(name):
    raw=(folder/name).read_bytes()
    allowed=set('BININT1 BININT2 BININT BINGET MEMOIZE TUPLE2 SHORT_BINUNICODE TUPLE3 LONG_BINGET MARK TUPLE EMPTY_DICT SETITEMS EMPTY_LIST APPENDS SETITEM FRAME PROTO STOP'.split())
    assert all(op.name in allowed for op,a,i in pickletools.genops(raw))
    return pickle.loads(raw)
L,U,M,swaps,up,B,autos,entry=read('begin.pkl')
def web(s):
    n=len(s)//4
    return [bond(i,p,n+j,rot[g]) for (i,p),(j,g) in s.items()]
start=next(iter(L))
en=next(iter(entry))
ids=list(L)+list(M)+list(B)
assert len(set(ids))==len(ids)
ix={g:i for i,g in enumerate(ids)}
w=np.array([1/autos[k] for k in ids])
def matrices(incidence=False):
    # Rows are the actual points in each parent, no rounding of combined weights.
    pieces=[];labels=[]
    for id,s in {**L,**M}.items():
        W=web(s)
        V,q,faces,_=point(W)
        face=dict(zip(s,faces))
        D={p:np.zeros((4,len(ids))) for p in q}
        for p,v in q.items():D[p][0,ix[id]]=-v/2
        for k,d in swaps.get(id,[]):
            ff=face[k[:2]]|face[k[2:4]]
            for p in ff:
                share=((p in face[k[:2]])+(p in face[k[2:4]]))/12 if incidence else 1/len(ff)
                D[p][1,ix[id]]+=share;D[p][1,ix[d]]-=share
        for k,r,d in {**U,**up}[id]:
            for p in face[k]:
                D[p][2,ix[id]]+=1/18;D[p][2,ix[d]]-=1/18
        if id==en:
            seam=[p for p,v in q.items() if v<1]
            assert len(seam)==6
            for p in seam:D[p][3,ix[id]]+=1/6;D[p][3,0]-=1/6
        pieces.extend(D.values());labels+=len(q)*[id]
    return np.array(pieces).transpose(1,0,2),np.array(labels)
def project(E):
    A=E/np.sqrt(w)
    _,s,v=np.linalg.svd(A,full_matrices=True)
    rank=sum(s>1e-10*s[0])
    k=v[rank:]
    p=k.T@k[:,0];prob=p@p
    ratios=np.array([p[0]**2,p[1:20]@p[1:20],p[20:]@p[20:]])/prob if prob>1.e-18 else None
    return rank,prob,ratios,np.linalg.norm(A@p),s[rank-1]
def check():
    assert all(Q(sum(v==k for _,v in swaps[j]),autos[j])==Q(sum(v==j for _,v in swaps[k]),autos[k]) for j in M for k in M)
    assert len(entry)==1 and ix[en]==1 and len(U[start])==60 and all(len(v)==120 for v in up.values())
    assert set(v for _,_,v in U[start])=={en}
    for s in [*L.values(),*M.values(),*B.values()]:
        analyse(web(s),sphere=True)
    print('layers',len(L),len(M),len(B),'start aut, entry aut',autos[start],autos[en])
    print('weight totals',*[str(sum(Q(1,autos[k]) for k in layer)) for layer in (L,M,B)])
    print('weighted flow 10 -> 20 and back under proj.py',len(U[start])/3*w[0],2*w[ix[en]],'back multiplicity needed',len(U[start])/3*w[0]/w[ix[en]])
    print('bend-off lower bound',w[0]/sum(w))
    for k in [start,en]:
        W=web({**L,**M}[k]);print('web',len(W)//2,analyse(W))
    W=web(read('balanced20.pkl'))
    print('balanced20',analyse(W,sphere=True),Counter(point(W)[1].values()),point(W)[3])
    assert sum(not any(point(web(s))[1].values()) for s in M.values())==1
    assert Counter(point(W)[1].values())=={0:20}
def scan(incidence):
    print('incidence counting',incidence)
    parts,lab=matrices(incidence)
    for beta,sg in [(0,-1),(.26893,-1),(.26893,1)]:
        for h in [.05,.1,.2,.5,1.]:
            E=np.einsum('i,ijk->jk',[beta,.514,sg*h,sg*2*h],parts)
            if not beta:assert np.max(abs(E.sum(axis=1)))<1e-12
            A=np.unique(np.round(E,13),axis=0)
            rank,p,ratios,err,last=project(A)
            r2,p2,*_=project(E)
            assert r2==rank and abs(p2-p)<1e-12
            print(beta,sg,h,'rows,rank',len(A),rank,'survival %.12g'%p,'shares',np.round(ratios,9) if ratios is not None else 'undefined','residual %.3g'%err,'last nonzero %.4g'%last)
            if not beta:assert p+1e-11>=w[0]/sum(w)
if __name__=='__main__':
    check()
    for incidence in [False,True]:scan(incidence)
