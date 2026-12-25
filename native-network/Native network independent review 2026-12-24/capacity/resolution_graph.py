"""Generate the exact invariant sector of the marked 10-unit model.
An edge index is a directed off-diagonal entry on the five seed colours.
Do not assume states with the same number of bonds are interchangeable.
"""
from resolution_seed import seed,completions,inv,mul,I,parity,outgoing
from itertools import permutations
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
from math import comb
import numpy as np
from scipy import sparse
assert __debug__
m=20
D=completions([])
N=1<<m
E=[(i,j) for i in range(5) for j in range(5) if i!=j]
def marked():
    lab={0:I};q=[0];G=defaultdict(list)
    for a,b,T in seed():
        G[a].append((b,inv(T)));G[b].append((a,T))
    for a in q:
        for b,t in G[a]:
            p=mul(lab[a],t)
            if b not in lab:lab[b]=p;q.append(b)
            assert lab[b]==p
    assert len(lab)==10 and all(parity(p)==(u>=5) for u,p in lab.items())
    by={(lab[a][4],lab[b][4]):(a,b,T) for a,b,T in seed()}
    return [by[e] for e in E]
def maps():
    lo=[];hi=[]
    for rev in [0,1]:
        for odd in [0,1]:
            for p in permutations(range(5)):
                if parity(p)!=odd:continue
                a=[1<<E.index((p[j],p[i]) if rev else (p[i],p[j])) for i,j in E]
                def lift(bits):
                    r=[0]
                    for j in bits:r.extend([x+j for x in r])
                    return r
                lo.append(lift(a[:10]));hi.append(lift(a[10:]))
    return np.array(lo,dtype=np.int32),np.array(hi,dtype=np.int32)
def bits(x):
    while x:
        a=x&-x;yield a.bit_length()-1;x-=a
def generate():
    T=marked()
    lo,hi=maps()
    rep=np.full((1024,1024),N,dtype=np.int32)
    for a,b in zip(lo,hi):
        np.minimum(rep,b[:,None]+a[None,:],out=rep)
    rep=rep.ravel()
    mass=np.bincount(rep,minlength=N)
    roots=np.flatnonzero(mass).tolist()
    print('ambient mask orbits',len(roots),flush=True)
    cells=[(1<<i)|(1<<(5+j)) for i,j in E]
    incident=[sum(1<<k for k,v in enumerate(cells) if v>>i&1) for i in range(10)]
    @lru_cache(None)
    def clean(x):
        return (lo[:,x&1023]|hi[:,x>>10]).reshape(4,60).min(axis=1).tolist()
    def code(x):
        comp=[]
        for k in bits(x):
            vs=cells[k];ed=1<<k
            for i in range(len(comp)-1,-1,-1):
                if comp[i][0]&vs:
                    b,a=comp.pop(i);vs|=b;ed|=a
            comp.append((vs,ed))
        if not comp:return ()
        return min(tuple(sorted(y)) for y in zip(*(clean(a) for b,a in comp)))
    # All components may choose their own permutation with common parity and A/B flag.
    # Isolates are recovered from the remaining counts of A and B cells.
    codeid={};r2i={};d=[];p=[];k=[];mult=[];example=[]
    for x in sorted(roots,key=lambda x:(x.bit_count(),x)):
        key=code(x);i=codeid.setdefault(key,len(codeid));r2i[x]=i
        dx=completions([T[j] for j in bits(x)])
        px=sum(0<(x&a)<a for a in incident)
        if i==len(k):
            d.append(dx);k.append(x.bit_count());p.append(px);mult.append(0);example.append(x)
        assert d[i]==dx and k[i]==x.bit_count() and p[i]==px and dx>0
        mult[i]+=int(mass[x])
    n=len(d)
    lookup=np.zeros(N,dtype=np.int32)
    for x,i in r2i.items():lookup[x]=i
    idx=lookup[rep]
    v=[(D*u)//di for u,di in zip(mult,d)]
    assert all(a*b==D*c for a,b,c in zip(v,d,mult))
    assert v[0]==1 and v[-1]==D and mult[-1]==mult[0]==1
    assert all(sum(u for u,j in zip(mult,k) if j==h)==comb(m,h) for h in range(m+1))
    up=defaultdict(dict);down={};rows=[];cols=[];fwd=[];back=[]
    for x in roots:
        i=r2i[x]
        y=Counter(int(idx[x^(1<<l)]) for l in bits(x))
        assert down.setdefault(i,y)==y
    for j,r in down.items():
        for i,b in r.items():
            a,rem=divmod(v[j]*b,v[i]);assert not rem and a>0
            up[i][j]=a;rows.append(i);cols.append(j);fwd.append(a);back.append(b)
    for i in range(n):
        assert sum(a*d[j] for j,a in up[i].items())==(m-k[i])*d[i]
        assert sum(down[i].values())==k[i]
    print('classes, adjacent class pairs, marked partial states',n,len(rows),sum(v))
    print('count by level',list(sorted(Counter(k).items())))
    # Directly enumerate additions on selected states independently of reverse counting.
    check={}
    for j in range(m+1):
        r=[i for i,z in enumerate(k) if z==j]
        for i in [r[0],r[len(r)//2],r[-1]]:
            z=outgoing([T[l] for l in bits(example[i])])
            hist=Counter()
            for b,a in up[i].items():hist[d[b]]+=a
            assert hist==Counter(z.values())
            check[i]=1
    print('direct extension-count histogram checks',len(check))
    return {x:np.array(y,dtype=np.int64) for x,y in dict(i=rows,j=cols,a=fwd,b=back,d=d,mult=mult,p=p,k=k,mask=example).items()}
if __name__=='__main__':
    z=generate()
    path=Path('resolution_graph.npz')
    if not path.exists():
        with path.open('xb') as f:np.savez_compressed(f,**z)
    else:
        with np.load(path) as f:assert all(np.array_equal(f[k],v) for k,v in z.items())
