"""Build elementary surface incidences with exact canonical strings, not hashes."""
from history_orbits import *
from collections import defaultdict
from itertools import combinations
import json
perm={p:i for i,p in enumerate(P)}
def graph(edges,n):
    A=[[None]*4 for i in range(n)]
    for a,p,b,g in edges:
        assert not A[a][p] and not A[b][g[p]]
        A[a][p]=(b,g);A[b][g[p]]=(a,inv(g))
    return A
def canon(E,n,marks):
    # Root at any vacant port, making it port zero. Transport root-to-local
    # frames down a canonical breadth-first spanning tree. Retain exact
    # neighbour indices and residual permutations, including every cycle.
    A=graph(E,n)
    best=None;maps=[]
    for i,adj in enumerate(A):
        for r,link in enumerate(adj):
            if link is not None:continue
            for p in P[6*r:6*r+6]:
                assert p[0]==r
                frames=[None]*n;idx=[-1]*n
                frames[i]=p;idx[i]=0;q=[i];code=bytearray()
                for a in q:
                    f=frames[a]
                    for l in f:
                        y=A[a][l]
                        if y is None:code.extend((255,0));continue
                        b,g=y;h=mul(g,f)
                        if idx[b]<0:
                            idx[b]=len(q);q.append(b);frames[b]=h
                        code.append(idx[b]);code.append(perm[mul(inv(frames[b]),h)])
                assert len(q)==n
                if best is None or code<best:best=code;maps=[]
                if code==best:maps.append((idx,frames))
    def norm(e):
        a,p,b,g=e
        images=[]
        for idx,f in maps:
            images.append(edge(idx[a],inv(f[a])[p],idx[b],mul(inv(f[b]),mul(g,f[a]))))
        return min(images),images.count(min(images))
    return bytes(best),len(maps),[norm(e) for e in marks]
def seed():
    raw=[list(map(int,t.split())) for t in (base/'irregular space/pk.txt').read_text().splitlines() if t.strip()]
    a,p,b,q,*G=raw[0]
    inn=[(u,r,v+5,tuple(g)) for u,r,v,*g in raw[1:]]
    ends={a,b+5}
    hood={v for u,r,v,g in inn if u==a}|{u for u,r,v,g in inn if v==b+5}
    tip=set(range(10))-ends-hood
    layer=lambda u,v: 1 if {u,v}&ends else 4 if {u,v}==tip else 3 if {u,v}&tip else 2
    assert Counter(layer(u,v) for u,r,v,g in inn)=={1:6,2:6,3:6,4:1}
    # No 2-cut inside the open donor.
    assert min(sum(((S>>u)^(S>>v))&1 for u,r,v,g in inn) for S in range(1,1023))>=3
    def ins(n,e):
        x,r,y,H=e
        X=next(z for z in rot if z[r]==q);Y=mul(H,mul(inv(X),tuple(G)))
        return [[(x,r,n+b+5,X),edge(n+a,p,y,Y)]]+[
        [(n+u,t,n+v,g) for u,t,v,g in inn if layer(u,v)==k] for k in range(1,5)]
    return ins
def representatives():
    data=getdata();names=ix.copy();aut=autos.copy()
    for i,s,p,b in data:
        for k,j,a in s+p:
            names.setdefault(j,len(names));aut[j]=a
    tbl={i:([(k,j) for k,j in swaps.get(i,[])],[(k,j) for k,t,j in {**U,**up}[i]]) for i in [*L,*M]}
    for i,s,p,b in data:tbl[i]=([(k,j) for k,j,_ in s],[(k,j) for k,j,_ in p])
    for i,s in {**L,**M,**B}.items():
        A=list(sym(s));n=len(s)//2;u=names[i];E=frozenset(cut(s,k) for k in s)
        for kind,ls in enumerate(tbl[i]):
            seen=set()
            for k,j in ls:
                v=names[j]
                if u>=v:continue
                sent=frozenset([cut(s,k)]) if kind else exchange(s,k)
                if sent in seen:continue
                orbit={frozenset(act(e,t) for e in sent) for t in A}
                seen.update(orbit)
                c=len(A)//len(orbit)
                old=sent if kind else frozenset([cut(s,k[:2]),cut(s,k[2:4])])
                yield u,v,n,len(A),aut[j],c,E-old,old,([] if kind else sent)
def build():
    insert=seed();idx={};C=[];holes=[];inc={};D=[];W=[];count=Counter()
    def reg(E,n,marks):
        key,c,a=canon(E,n,marks)
        if key not in idx:
            idx[key]=len(C);C.append(c);holes.append(len(E))
        i=idx[key]
        assert C[i]==c and holes[i]==len(E)
        return i,a
    def cut1(E,n,e,dest):
        p,[(m,c)]=reg(E,n,[e])
        assert inc.setdefault((p,m),(dest,c))==(dest,c)
        assert c==C[p],(p,dest,c,C[p])
        return p
    for u,v,n,cu,cv,ch,E,old,new in representatives():
        if not new:
            e,=old
            p=cut1(E,n,e,u)
            assert C[p]==ch,(u,v,C[p],ch)
            layers=insert(n,e)
            last,=layers[-1]
            T=E.union(*layers[:-1])
            q=cut1(T,n+10,last,v)
            assert C[q]==ch,(u,v,C[q],ch)
            D.append((u,v,p,q,ch))
            count[(u,v,n,n+10,cu,cv,ch,cu//ch,cv//ch)]+=1
        else:
            a,b=sorted(old);d,f=sorted(new)
            hub,actions=reg(E,n,[a,b,d,f])
            pp=[]
            for (dest,l,r),(mark,c) in zip([(u,a,b),(u,b,a),(v,d,f),(v,f,d)],actions):
                p=cut1(E|{l},n,r,dest)
                assert inc.setdefault((hub,mark),(-p-1,c))==(-p-1,c)
                pp.append(p)
            W.append((u,v,hub,*pp,ch))
            count[(u,v,n,n,cu,cv,ch,cu//ch,cv//ch)]+=1
    assert count==Counter(tuple(map(int,r.values())) for r in csv.DictReader(open('history_edges.csv')))
    assert len({p for u,v,p,q,c in D})==len(D)==len({q for u,v,p,q,c in D})
    ext=defaultdict(set)
    for (p,m),(d,c) in inc.items():
        if d>=0:ext[p].add(d)
    assert max(map(len,ext.values()))==1
    print('surface classes',len(C),'one cut',len(ext),'two cuts',len(C)-len(ext),'moves',len(inc))
    print('distinct join and swap orbits',len(D),len(W))
    print('first 20',D[:6],W[:2])
    # Keep orbit keys for nested support selection.
    keys={};X=[]
    for (p,m),(d,c) in inc.items():
        if d<0:
            keys.setdefault((p,-1-d),[]).append(c)
    # A single pair may have more than one edge orbit; assign exact event membership below.
    print('parallel cut incidences',Counter(len(l) for l in keys.values()))
    return dict(C=C,holes=holes,close=[(p,d,c) for (p,m),(d,c) in inc.items() if d>=0],joins=D,swaps=W,second=[(p,q,l) for (p,q),l in keys.items()])
if __name__=='__main__':
    payload=build()
    fn=Path('present_graph.json')
    text=json.dumps(payload,separators=(',',':'))
    if fn.exists():assert fn.read_text()==text
    else:fn.open('x').write(text)
