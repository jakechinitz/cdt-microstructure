"""Local size operator tests. Read-only; python -B size_kernel.py.
Only the 10-cell ball, simple cages with four distinct neighbours. A placement
is a marked oriented host face. Use actual edge-star memberships throughout.
"""
from balance_crosscheck import base,bond,quotient,flat,analyse,insert,exact_bends
from transition import G,describe,remove
from geometry import F
import numpy as np
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import combinations,product
import tarfile
assert __debug__
beta=.26893
def saved(key):
    with tarfile.open(base/'irregular space/irregular_data.tgz','r:gz') as a:
        lines=a.extractfile(key).read().splitlines()
    n=int(lines[0])
    return [bond(c,r,n+d,tuple(p)) for c,r,d,*p in [map(int,row.split()) for row in lines[1:]]]

def edge_data(w):
    _,E,graph,_=quotient(w)
    stars=defaultdict(list)
    for seg in graph:stars[E(seg)].append(seg[0])
    assert all(len(set(x))==len(x) for x in stars.values())
    rims=[]
    for a,r,*_ in w:
        rim=[E((a,tuple(sorted((x,F[r][i-1]))))) for i,x in enumerate(F[r])]
        assert len(set(rim))==6
        rims.append(frozenset(rim))
    assert Counter(e for rim in rims for e in rim)==Counter({e:len(v) for e,v in stars.items()})
    return stars,rims

def drop(stars,rim,prior=(),style='loss'):
    x=defaultdict(Q)
    for e in rim:
        l=len(stars[e])+4*(e in prior)
        u=Q(4,l*(l+4)) if style=='loss' else Q(1,6*l)
        for i in stars[e]:x[i]+=u
    return dict(x)

def collect(w):
    n=len(w)//2
    vertices,h,links,pf,pc=analyse(w)
    assert links=={4:vertices} and not pf and not pc
    stars,rims=edge_data(w)
    bend=exact_bends(w)
    out=[drop(stars,rim) for rim in rims]
    r=np.zeros(n)
    minmax=[]
    count=Counter()
    radii=[]
    old=defaultdict(set)
    for a,_,b,*_ in w:old[a].add(b);old[b].add(a)
    for edge,rim,d in zip(w,rims,out):
        v=sum(d.values())
        assert v==sum(Q(4,len(stars[e])+4) for e in rim)
        assert sum(drop(stars,rim,style='uniform').values())==1
        for c,val in d.items():r[c]+=float(val/v)
        minmax.append(float(v))
        lengths=set(len(stars[e]) for e in rim)
        count['same length']+=len(lengths)==1
        ratios={bend[c]/val for c,val in d.items()}
        count['proportional']+=len(ratios)==1
        count['zero original']+=ratios=={Q(0)}
        count['already negative']+=any(bend[c]<0 for c in d)
        here={edge[0],edge[2]}
        radius=0
        while not d.keys()<=here:
            here=here|set.union(*(old[i] for i in here))
            radius+=1
        radii.append(radius)
    assert np.isclose(r.sum(),2*n)
    summary=lambda z:tuple(round(float(x),6) for x in (min(z),np.median(z),max(z)))
    print('N, faces, excess loops, longest ring',n,len(w),sum(h.values())-2*n,max(h))
    print('support size min,median,max',summary([len(d) for d in out]),'radius from closer endpoint',summary(radii))
    print('total old loss min,median,max',summary(minmax),'loss weights row sums',summary(r),dict(count))
    return stars,rims,bend,out

def check_birth(w,i,stats):
    stars,rims,bend,out=stats
    n=len(w)//2
    u=insert(w,w[i])
    assert set(remove(u,n))==set(w)
    v,h,L,p,c=analyse(u)
    assert not p and not c and L=={4:v}
    after=exact_bends(u)
    assert {j:x-y for j,(x,y) in enumerate(zip(bend,after)) if x!=y}==out[i]
    assert sum(after[n:])==4+sum(out[i].values())
    rise=Counter({4:24})
    for z in rims[i]:
        l=len(stars[z])
        rise[l]-=1
        rise[l+4]+=1
    before=analyse(w)[1]
    assert dict(Counter(before)+rise)==h
    return u

def split(z,d):
    return np.array([float(d.get(i,0)) for i in z])

def pair_class(x,y,jump):
    # Rank in exact rational arithmetic via pivot elimination.
    basis={}
    for a in (x,y,jump):
        v=dict(a)
        for p,row in basis.items():
            if p in v:
                val=v[p]
                for k,r in row.items():
                    q=v.get(k,0)-val*r
                    if q:v[k]=q
                    elif k in v:del v[k]
        if v:
            p=next(iter(v))
            basis[p]={i:j/v[p] for i,j in v.items()}
    return len(basis)

def shift(stars,common):
    d=defaultdict(Q)
    for e in common:
        l=len(stars[e])
        delta=Q(-32,l*(l+4)*(l+8))
        for j in stars[e]:d[j]+=delta
    return dict(d)

def pair_scan(w,stats):
    stars,rims,bend,out=stats
    pairs=Counter(); witness=None
    near=defaultdict(list)
    for i,f in enumerate(w):
        near[f[0]].append(i)
        near[f[2]].append(i)
    candidates=sorted({tuple(sorted(p)) for group in near.values() for p in combinations(group,2)})
    assert len(candidates)==6*len(w)//2
    for i,j in candidates:
        common=rims[i]&rims[j]
        assert common
        delta=shift(stars,common)
        rank=pair_class(out[i],out[j],delta)
        pairs[rank]+=1
        if rank==3 and (witness is None or (len(out[i])+len(out[j]),i,j)<witness[0]):
            witness=((len(out[i])+len(out[j]),i,j),delta)
    print('all incident pairs by rank of two losses and shared change',dict(pairs))
    return witness[0][1:]

def reordered(w,n):
    def swap(c):return c+10 if n<=c<n+10 else c-10 if n+10<=c<n+20 else c
    return {(swap(a),r,swap(b),s,t) for a,r,b,s,t in w}

def square(w,stats,i,j):
    stars,rims,B,out=stats
    n=len(B)
    x=check_birth(w,i,stats)
    y=check_birth(w,j,stats)
    xy=insert(x,w[j]);yx=insert(y,w[i])
    assert reordered(yx,n)==set(xy)
    assert set(remove(xy,n+10))==set(x)
    assert set(remove(yx,n+10))==set(y)
    B1,B2,B3=[exact_bends(u) for u in (x,y,xy)]
    a,b=out[i],out[j]
    jump=shift(stars,rims[i]&rims[j])
    assert all(B1[c]-B3[c]==b.get(c,0)+jump.get(c,0) and
               B2[c]-B3[c]==a.get(c,0)+jump.get(c,0) for c in range(n))
    assert sum(B3)==sum(B)+8
    ids=sorted(a.keys()|b.keys())
    x,y,u=map(lambda z:split(ids,z),(a,b,jump))
    wedge=lambda v,w:np.outer(v,w)-np.outer(w,v)
    P=wedge(x,y+u)
    R=wedge(y,x+u)
    S=np.linalg.svd(np.array([P.ravel(),R.ravel()]),compute_uv=False)
    assert S[1]>1e-9
    print('square witness',describe(w[i]),describe(w[j]),'two path wedge singular values',S)
    M=[]
    for c in ids:
        row=[a.get(c,0),b.get(c,0),jump.get(c,0)]
        if len(M)==np.linalg.matrix_rank(np.array([r for k,r in M]+[row],float))-1:
            M.append((c,row))
        if len(M)==3:break
    r,s,t=[v for k,v in M]
    det=sum(r[k]*(s[(k+1)%3]*t[(k+2)%3]-s[(k+2)%3]*t[(k+1)%3]) for k in range(3))
    assert det
    print('witness minor',[(k,list(map(str,row))) for k,row in M], 'det',str(det))
    return ids

def main():
    for key in ['flat54','a5','a8','g1']:
        print(key,flush=True)
        w=flat(3) if key=='flat54' else saved(key)
        stats=collect(w)
        i,j=pair_scan(w,stats)
        if key!='g1':square(w,stats,i,j)
        for k in sorted(set([min(range(len(w)),key=lambda k:len(stats[-1][k])),max(range(len(w)),key=lambda k:len(stats[-1][k]))])):
            check_birth(w,k,stats)
        print('direct insertion, index exchange and inverse checks passed where tested',flush=True)
if __name__=='__main__':main()
