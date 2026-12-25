"""Build orbit counts from original local move tables. No generator is executed."""
from face_clock_check import *
from itertools import permutations
from functools import lru_cache
import csv
from pathlib import Path
@lru_cache(None)
def mul(p,q):return tuple(p[j] for j in q)
@lru_cache(None)
def inv(p):return tuple(p.index(i) for i in range(4))
I=tuple(range(4)); P=list(permutations(I))
def links(s):
    n=len(s)//4
    adj=[{} for _ in range(2*n)]
    for (a,r),(b,g) in s.items():
        t=rot[g];adj[a][r]=(n+b,t);adj[n+b][t[r]]=(a,inv(t))
    return adj
def sym(s,target=None):
    # Choose image of root and root frame. G' f_A = f_B G fixes all other frames.
    A=links(s)
    D=A if target is None else links(target)
    for root in range(len(A)):
        for p in P:
            seen={0:(root,p)}
            todo=[0];used={root}
            ok=True
            for a in todo:
                u,f=seen[a]
                for r,(b,G) in A[a].items():
                    v,R=D[u][f[r]]
                    h=mul(R,mul(f,inv(G)))
                    if b in seen:
                        if seen[b]!=(v,h):ok=False;break
                    else:
                        if v in used:ok=False;break
                        seen[b]=(v,h);used.add(v);todo.append(b)
                if not ok:break
            if ok:
                assert len(seen)==len(A)
                yield seen
def edge(a,r,b,G):
    return (a,r,b,G) if a<b else (b,G[r],a,inv(G))
def act(e,t):
    a,r,b,g=e
    u,f=t[a];v,h=t[b]
    return edge(u,f[r],v,mul(h,mul(g,inv(f))))
def cut(s,k):
    a,r=k;b,g=s[k]
    return edge(a,r,len(s)//4+b,rot[g])
def exchange(s,m):
    a,p,c,q,i,j=m
    _,_,b,g=cut(s,(a,p));_,_,d,h=cut(s,(c,q))
    return frozenset((edge(a,p,d,[r for r in rot if r[p]==h[q]][i]),edge(c,q,b,[r for r in rot if r[q]==g[p]][j])))
def donor():
    rows=[list(map(int,t.split())) for t in (base/'irregular space/pk.txt').read_text().splitlines() if t.strip()]
    a,p,b,q,*G=rows[0]
    s={(u,r):(v,rot.index(tuple(g))) for u,r,v,*g in rows[1:]}
    assert G[p]==q and (a,p) not in s
    s[a,p]=(b,rot.index(tuple(G)))
    assert len(list(sym(s,L[start])))==240
    A=list(sym(s));assert len(A)==240
    for key in s:
        a,r,b,G=cut(s,key)
        stab=[t for t in A if t[a][0]==a and t[b][0]==b]
        assert len(stab)==6
        assert len({t[b][1] for t in stab})==6
        for H in rot:
            for p in I:
                xy={(X,mul(H,mul(inv(X),G))) for X in rot if X[p]==G[r]}
                assert len(xy)==3
                for X,Y in xy:
                    orbit={(mul(t[b][1],X),mul(Y,inv(t[a][1]))) for t in stab if t[b][1] in rot}
                    assert orbit==xy
    print('Donor test OK, 20 cuts x 12 host maps x 4 ports x 3 turns, old exterior fixed')
def build():
    d=getdata()
    names=ix.copy();aut=autos.copy()
    for i,s,p,b in d:
        for k,j,a in s+p:
            names.setdefault(j,len(names))
            assert aut.setdefault(j,a)==a
    tbl={i:([(k,j,aut[j]) for k,j in swaps.get(i,[])],[(k,j,aut[j]) for k,t,j in {**U,**up}[i]],[]) for i in [*L,*M]}
    tbl.update({i:(s,p,b) for i,s,p,b in d})
    src={**L,**M,**B}
    data={}
    for i,(sw,add,back) in tbl.items():
        s=src[i];A=list(sym(s))
        assert len(A)==aut[i],(names[i],len(A),aut[i])
        for kind,ls in enumerate((sw,add)):
            loc={}
            for k,j,a in ls:
                pattern=frozenset([cut(s,k)]) if kind else exchange(s,k)
                assert loc.setdefault(pattern,j)==j
            assert len(loc)*(3 if kind else 1)==len(ls)
            seen=set()
            for pat,j in loc.items():
                if pat in seen:continue
                orbit={frozenset(act(e,t) for e in pat) for t in A}
                assert all(loc[z]==j for z in orbit)
                seen.update(orbit)
                c,rem=divmod(len(A),len(orbit));assert rem==0
                b,rem=divmod(aut[j],c);assert rem==0
                data.setdefault((names[i],names[j]),[]).append((c,len(orbit),b))
    for i,_,_,back in d:
        for j in set(z for k,z in back):
            assert sum(q[2] for q in data[names[j],names[i]])==sum(z==j for k,z in back)
    C={names[i]:v for i,v in aut.items()}
    with open('four_graph.csv') as f:edges=[tuple(map(int,row.values())) for row in csv.DictReader(f)]
    out=[];stats=Counter()
    for u,v,n,m,a,b in edges:
        parts=data[u,v]
        r=3 if n!=m else 1
        assert sum(x for c,x,y in parts)*r==a and sum(y for c,x,y in parts)*r==b
        if n==m and v<174:assert sorted(parts)==sorted((c,y,x) for c,x,y in data[v,u])
        stats[n,m,v<174,len(parts)]+=1
        if 1 in (u,v):print(u,v,C[u],C[v],parts)
        for c,x,y in sorted(parts):out.append((u,v,n,m,C[u],C[v],c,x,y))
    print('Orbits per pair (N, M, in core, #orbits)',stats)
    print('core histories',sum(t[1]<174 for t in out),'total',len(out))
    fn=Path('history_edges.csv')
    if fn.exists():
        with fn.open() as f:assert out==[tuple(map(int,row.values())) for row in csv.DictReader(f)]
        print('Existing table verified')
        return
    with fn.open('x',newline='') as f:
        w=csv.writer(f);w.writerow('u v Nu Nv Cu Cv Ch from_u from_v'.split());w.writerows(out)
if __name__=='__main__':donor();build()
