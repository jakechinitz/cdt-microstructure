"""Enumerate all quadrilateral x cycle trades, using only archived frames."""
from itertools import combinations as pairs
from collections import Counter,defaultdict
from pathlib import Path
import sys,struct
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent))
from build import OFFSET,save
from verify import previous
from whole_run import expand,decode
times=[88800,100000,80800,64800,48000,24000,800]
def load(t):
    raw=expand(previous(10,'even',t).read_bytes(),10)
    assert decode(raw,10)[0]==t
    m=decode(raw,10)[2]
    A=[];d={};deg=Counter();stars=defaultdict(list)
    for i in range(m):
        v=struct.unpack_from('<25i',raw,OFFSET+100*i)
        p=v[:5]
        deg.update(p)
        A.append(p)
        for (a,b),l in zip(pairs(p,2),v[5:15]):
            d[a,b]=l;d[b,a]=-l
            stars[min(a,b),max(a,b)].append(i)
    return raw,A,d,stars,deg
def rings(A,d,stars):
    for (x,z),star in stars.items():
        if len(star)<6 or len(star)%2:continue
        m=len(star)//2
        triples=[tuple(sorted(set(A[i])-{x,z})) for i in star]
        counts=Counter(j for tri in triples for j in tri)
        if len(counts)!=m+2:continue
        for b,c in pairs(sorted(j for j in counts if counts[j]==m),2):
            if (b,c) in d:continue
            edges={tuple(j for j in tri if j!=b) for tri in triples if b in tri}
            if len(edges)!=m or edges!={tuple(j for j in tri if j!=c) for tri in triples if c in tri}:continue
            g=defaultdict(set)
            for j,k in edges:g[j].add(k);g[k].add(j)
            assert len(g)==m and all(len(u)==2 for u in g.values())
            seq=[min(g)]
            while True:
                v=min(g[seq[-1]]-set(seq[-2:]))
                if v==seq[0]:break
                seq.append(v)
            assert len(seq)==m
            yield (x,z,b,c,*seq)
if __name__=='__main__':
 for t in times:
    raw,A,d,S,D=load(t);v=max(D,key=D.get)
    R=list(rings(A,d,S))
    print(t,v,D[v],len(R),'m:',dict(Counter(len(r)-4 for r in R)),'down',sum(v in r[:2] for r in R),'up',sum(v in r[2:4] for r in R))
    f=home/str(t)
    save(f/'input.state',raw)
    save(f/'rings.txt',''.join(' '.join(map(str,[len(r)-4,*r]))+'\n' for r in R).encode())
