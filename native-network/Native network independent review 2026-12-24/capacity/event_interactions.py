"""Count rings directly by cycles of the edge-incidence graph.
Compute the exact multilinear polynomial on each compatible sector.
"""
from event_second import *
from geometry import quotient
from collections import defaultdict
def ringedges(D):
    s={(a,r):(b-15,rot.index(g)) for (a,r),(b,g) in D.items() if a<15}
    w=web(s)
    _,_,G,_=quotient(w)
    return {frozenset((x,y)) for x in G for j,y in G[x]}
def run():
    weights=Counter(j for k,r,j in up[en])
    summary=Counter();tot=0;nonlocalpairs=0;hist=Counter();cc=Counter();classify=Counter()
    for c,sw,add,back in getdata():
        s=B[c];D=adj(s);rows=list(find(D))
        def support(m):
            return {m[0],m[2],D[m[:2]][0],D[m[2:4]][0]}
        ms=sorted({m for z,mid in rows for m,t,_ in sw if support(m)<=mid})
        update=[];base=ringedges(D);actions=[]
        for m in ms:
            Y=switched(s,m)
            update.append({k:a for k,a in Y.items() if a!=D[k]})
            r=ringedges(Y);actions.append((base-r,r-base))
        clash=[(i,j) for i,j in combinations(range(len(ms)),2) if update[i].keys()&update[j].keys()]
        for i,j in clash:cc[len(update[i].keys()&update[j].keys()),len(support(ms[i])&support(ms[j]))]+=1
        assert len({a for e in clash for a in e})==2*len(clash)
        coeff={}
        for x in range(1<<len(ms)):
            if any(x>>i&1 and x>>j&1 for i,j in clash):continue
            edges=base.copy()
            for i,(cut,paste) in enumerate(actions):
                if x>>i&1:
                    assert cut<=edges
                    edges.difference_update(cut);edges.update(paste)
            g=defaultdict(list)
            for a,b in edges:g[a].append(b);g[b].append(a)
            assert len(g)==360 and all(len(v)==2 for v in g.values())
            n=0
            while g:
                u=next(iter(g));n+=1
                while u in g:
                    a,b=g.pop(u);u=a if a in g else b
            coeff[x]=n
            if not x:assert n==data(D)[2]
        tot+=len(coeff)
        for i in range(len(ms)):
            for x in coeff:
                if x>>i&1:coeff[x]-=coeff[x^(1<<i)]
        summary[max(x.bit_count() for x,w in coeff.items() if w)]+=1
        stats=Counter((x.bit_count(),w) for x,w in coeff.items() if w and x)
        hist.update(stats)
        for i,j in combinations(range(len(ms)),2):
            if (i,j) not in clash:classify[len(support(ms[i])&support(ms[j])),coeff[(1<<i)|(1<<j)]]+=1
        for x,w in coeff.items():
            if x.bit_count()==2 and w:
                a,b=[support(m) for i,m in enumerate(ms) if x>>i&1]
                nonlocalpairs+=int(not (a&b))
        if c in weights:print(c,'interactions',stats)
    print('total incl empty',tot,'max degree',summary,'coefficients',hist,'pairs without common cell',nonlocalpairs,'conflicts (common ports,common cells)',cc,'compatible pairs (common cells,coefficient)',classify)
if __name__=='__main__':run()
