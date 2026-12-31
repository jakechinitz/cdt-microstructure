import numpy as np,itertools as it,sys,time
rng=np.random.default_rng(5);t0=time.time()
tn=np.exp(2j*np.pi*np.arange(7)/7);from math import comb
Vm=np.array([[t**m for m in range(7)] for t in tn]);Vi=np.linalg.inv(Vm)
G=Vi.T@np.array([[(-1)**m/comb(6,m) if n==6-m else 0 for n in range(7)] for m in range(7)])@Vi
W=np.stack([np.ones(7),tn],1)
def br(a,b):return a[...,0]*b[...,1]-a[...,1]*b[...,0]
def cell(c,legs):
    # legs: list of 4 spinor arrays, external shape (2,), internal (7,2); returns tensor over internal legs
    d=sum(l.ndim==2 for l in legs);k=0;L=[]
    for l in legs:
        if l.ndim==2:L.append(l.reshape((1,)*k+(7,)+(1,)*(d-1-k)+(2,)));k+=1
        else:L.append(l.reshape((1,)*d+(2,)))
    A=br(L[0],L[1])*br(L[2],L[3]);B=br(L[0],L[2])*br(L[1],L[3]);o=0
    for j in range(7):o=o+c[j]*A**j*B**(6-j)
    return o
def rank(V,edges,ext,nf,need,extra=6,tol=1e-7):
    # ext[v]: faces of external facets of cell v
    n=need+extra;C=rng.normal(size=(n,V,7))+1j*rng.normal(size=(n,V,7));Z=rng.normal(size=(n,nf,2))+1j*rng.normal(size=(n,nf,2));Z/=np.linalg.norm(Z,axis=2,keepdims=True)
    inc=[[e for e,(a,b) in enumerate(edges) if v in(a,b)] for v in range(V)];M=np.zeros((n,n),complex)
    for p in range(n):
        # basis tensors per cell linear in c
        T=[]
        for v in range(V):
            legs=[W]*len(inc[v])+[Z[p,f] for f in ext[v]];T.append(np.array([cell(np.eye(7)[j],legs) for j in range(7)]))
        for s in range(n):
            ten=[(list(inc[v]),np.tensordot(C[s,v],T[v],1)) for v in range(V)]
            seen=set()
            while len(ten)>1:
                best=None
                for i,j in it.combinations(range(len(ten)),2):
                    q=set(ten[i][0])&set(ten[j][0])
                    if q:
                        sz=len(ten[i][0])+len(ten[j][0])-2*len(q)
                        if best is None or sz<best[0]:best=(sz,i,j,q)
                _,i,j,q=best;Jl,Jt=ten.pop(j);Il,It=ten.pop(i);q=sorted(q)
                for e in q:
                    ax=Il.index(e);It=np.moveaxis(np.tensordot(It,G,(ax,0)),-1,ax)
                R=np.tensordot(It,Jt,([Il.index(e) for e in q],[Jl.index(e) for e in q]));ten.append(([x for x in Il if x not in q]+[x for x in Jl if x not in q],R))
            M[p,s]=ten[0][1]
    M/=np.abs(M).max(1,keepdims=True)+1e-300;M/=np.abs(M).max(0,keepdims=True)+1e-300
    sv=np.linalg.svd(M,compute_uv=False);return int((sv>tol*sv[0]).sum()) if sv[0]>1e-200 else 0
def assigns(V,edges,cnt):
    free=[4-sum(v in e for e in edges) for v in range(V)];out=set()
    def rec(v,left,acc):
        if v==V:out.add(tuple(acc));return
        for m in it.combinations_with_replacement(range(len(cnt)),free[v]):
            l=list(left)
            for f in m:l[f]-=1
            if min(l)>=0:rec(v+1,l,acc+[m])
    rec(0,list(cnt),[]);return sorted(out)
if __name__=='__main__':
    ring=[(i,(i+1)%6) for i in range(6)]
    print('paper 2-2 six-ring, r=3: rank',rank(6,ring,[(0,1),(0,2),(1,2),(1,3),(2,3),(0,3)],4,19),'need 19')
    print('paper 3-1 chain, r=3: rank',rank(4,[(0,1),(1,2),(2,3)],[(0,1,2),(1,2),(1,3),(2,3,3)],4,7),'need 7')
    print('3-1 star, one facet of each arm on each side: rank',rank(4,[(0,1),(0,2),(0,3)],[(0,),(1,2,3),(1,2,3),(1,2,3)],4,7),'need 7','sec %.0f'%(time.time()-t0),flush=True)
    for nm,E in(('path',[(0,1),(1,2),(2,3),(3,4)]),('fork',[(0,1),(1,2),(2,3),(1,4)]),('star',[(0,1),(0,2),(0,3),(0,4)])):
        A=assigns(5,E,(3,3,3,3));
        # a leaf whose three facets are all on one face gives zero
        A=[a for a in A if not any(len(m)==3 and len(set(m))==1 for m in a)]
        seen=set();B=[]
        for a in A:
            key=min(tuple(tuple(sorted(p[f] for f in m)) for m in a) for p in it.permutations(range(4)))
            if key not in seen:seen.add(key);B.append(a)
        rng.shuffle(B);h={};k=0;ex=None
        for a in B:
            if time.time()-t0>{'path':60,'fork':110,'star':160}[nm]:break
            q=rank(5,E,a,4,19,2);h[q]=h.get(q,0)+1;k+=1
            if q==max(h):ex=a
        print('5-cell',nm,'distinct',len(B),'tested',k,'ranks',dict(sorted(h.items())),'best',ex,flush=True)
