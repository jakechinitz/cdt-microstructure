"""Closed simplicial complexes, global reversal unmarked. All IDs arbitrary."""
from pathlib import Path
import sys,itertools as it,collections as co,json,csv,math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Simplex without slices'))
from causal import check,dirty_faces,seed
from itertools import combinations as C
import numpy as np
def key(K,T):
    # All ordered root simplices with least incidence signature are tried.
    # A map of one ordered simplex forces the map across each glued facet.
    neigh=co.defaultdict(list);deg=co.Counter();tn=co.Counter();root={}
    for e in T:tn.update(e)
    for s in K:
        deg.update(s)
        for j in range(5):neigh[s[:j]+s[j+1:]].append(s[j])
    assert all(len(x)==2 and x[0]!=x[1] for x in neigh.values())
    V={i:(deg[i],tn[i]) for i in deg}
    ec=co.Counter(e for s in K for e in C(s,2))
    nbr=co.defaultdict(list)
    for (i,j),n in ec.items():
        nbr[i].append((j,n,(i,j) in T));nbr[j].append((i,n,(i,j) in T))
    for _ in range(5):
        col={i:(V[i],tuple(sorted((n,t,V[j]) for j,n,t in nbr[i]))) for i in V}
        ranks={v:k for k,v in enumerate(sorted(set(col.values())))}
        V={i:ranks[v] for i,v in col.items()}
    def identify(s):
        return {i:(V[i],tuple(sorted((V[j],ec[min(i,j),max(i,j)],(min(i,j),max(i,j)) in T) for j in s if j!=i))) for i in s}
    for s in K:root[s]=tuple(sorted(identify(s).values()))
    sig=min(root.values())
    best=None;aut=0
    for s,ss in root.items():
        if sig!=ss:continue
        local=identify(s)
        for p in it.permutations(s):
            if tuple(local[i] for i in p)!=sig:continue
            d=dict(zip(p,range(5)));q=[p];visited={s};word=[]
            for a in q:
                for i,x in enumerate(a):
                    f=a[:i]+a[i+1:]
                    u,v=neigh[tuple(sorted(f))]
                    y=v if x==u else u
                    word.append(d.setdefault(y,len(d)))
                    b=f+(y,);z=tuple(sorted(b))
                    if z not in visited:q.append(b);visited.add(z)
            assert len(q)==len(K)
            code=(tuple(word),tuple(sorted(tuple(sorted((d[i],d[j]))) for i,j in T)))
            if best is None or code<best:best=code;aut=1
            elif code==best:aut+=1
    return best,aut
def facets(K,k):
    r=co.defaultdict(list)
    for s in sorted(K):
        for f in C(s,k):r[f].append(s)
    return r
def proposals(K,T,reverse=False):
    # Return the new geometry and changed patch. 2-4 or 4-2.
    q=2 if reverse else 4
    S=facets(K,q);dual=facets(K,6-q)
    for f,star in S.items():
        if len(star)!=6-q:continue
        b=tuple(sorted(set().union(*star)-set(f)))
        if len(b)!=6-q or b in dual:continue
        new={tuple(sorted((*b,*a))) for a in C(f,q-1)}
        for toggle in ([f] if reverse else [None,b]):
            yield K.difference(star)|new,(T^{toggle} if toggle else T),new.union(star)
def split_moves(K,T,reverse=False):
    if not reverse:
        m=1+max(max(s) for s in K)
        adj=facets(K,2)
        for e in sorted(T):
            old=adj[e]
            if len(old)!=4:continue
            new={tuple(sorted((set(s)-{i})|{m})) for s in old for i in e}
            yield K.difference(old)|new,(T-{e})|{(i,m) for i in e},new.union(old)
    else:
        for (m,),old in facets(K,1).items():
            if len(old)!=8:continue
            z={f for f in T if m in f}
            if len(z)!=2:continue
            e=tuple(sorted(set().union(*z)-{m}))
            if any(e in C(s,2) for s in K):continue
            new={tuple(sorted((set(s)-{m})|set(e))) for s in old}
            if len(new)!=4 or any(len(s)!=5 for s in new):continue
            if {tuple(sorted((set(s)-{i})|{m})) for s in new for i in e}!=set(old):continue
            yield K.difference(old)|new,(T-z)|{e},new.union(old)
def observable(K,T):
    triangles=facets(K,3);nv=len(set().union(*K));n=len(K)
    A=math.log(2);theta=math.acos(.25)
    direct=math.fsum(A*(1-len(star)*theta/(2*math.pi)) for star in triangles.values())
    reduced=A*(2*nv+(2-5*theta/math.pi)*n)
    assert abs(reduced-direct)<1e-10
    return dict(N4=n,N0=nv,T=len(T),lnW=direct)
def build():
    ix={};arr=[];meta=[];mc=co.Counter()
    def lookup(K,T,insert=False):
        z,a=key(K,T)
        if z not in ix:
            if not insert:return None
            assert check(K,T)[0]=='ok'
            ix[z]=len(arr);arr.append((K,T))
            meta.append(dict(id=ix[z],aut=a,**observable(K,T)))
        return ix[z]
    lookup(*seed(),True)
    for i,(K,T) in enumerate(arr):
        if len(K)>=84:continue
        for gen in ([proposals,split_moves] if len(K)==80 else [proposals]):
            for J,L,changed in gen(K,T):
                if check(J,L,dirty=dirty_faces(changed))[0]!='ok':continue
                mc[i,lookup(J,L,True)]+=1
        print('forward',i,'classes',len(arr),flush=True)
    for i,(K,T) in enumerate(arr):
        if len(K)==80:continue
        for gen in ([proposals,split_moves] if len(K)==84 else [proposals]):
            for J,L,changed in gen(K,T,True):
                if check(J,L,dirty=dirty_faces(changed))[0]!='ok':continue
                j=lookup(J,L)
                if j!=None:mc[i,j]+=1
    for (i,j),count in mc.items():
        assert count*meta[j]['aut']==mc[j,i]*meta[i]['aut'],(i,j,count,mc[j,i],meta[i],meta[j])
    print('states',len(arr),'types',co.Counter((v['N4'],v['N0']) for v in meta),'root aut',meta[0]['aut'],'pairs',len(mc)//2)
    with open('fixture.json','x') as f:json.dump(dict(states=[dict(**v,simplices=sorted(K),timelike=sorted(T)) for v,(K,T) in zip(meta,arr)],moves=[[i,j,n] for (i,j),n in sorted(mc.items())]),f)
if __name__=='__main__':build()
