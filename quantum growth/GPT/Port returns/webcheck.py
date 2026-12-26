"""Compare theoretical side slot counts against actual arrows in the directed history."""
from pathlib import Path
import numpy as np
import sys, csv
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Valley test'))
from multi import Web
from inventory import routing

O=(0,0,0,0)
P=[O]+[tuple(s*int(i==j) for i in range(4)) for j in range(1,4) for s in (-1,1)]
E=tuple((i,0) if i%2 else (0,i) for i in range(1,7))
def check(x):
    w=Web([(0,[p for p,n in zip(P,x) for _ in range(n)])],R=3.4,bounds=P)
    def idx(i,r):return w.ix[P[i],(r,0,0,0)]
    # Every selected axial chain has k+1 links, of which k are new.
    for i,k in enumerate(x):
        path=[idx(i,r) for r in range(k+1)]+[w.ix[(1,*P[i][1:]),O]]
        assert all(w.out[s,0]==t for s,t in zip(path,path[1:]))
    assert max(map(len,w.pv.values()))<=4 and max(map(len,w.nb))<=4
    signals=0;idle=0;first=0;half=0
    for a,b in E:
        f=(max(a,b)+1)//2
        assert w.out[idx(a,0),f]==idx(b,0)
        for i,j,reverse in [(a,b,False),(b,a,True)]:
            def present(r):
                s=idx(i,r)
                if reverse:
                    incoming=[u for u,g in w.pv[s] if g==f]
                    assert len(incoming)<=1
                    v=incoming[0] if incoming else None
                else:v=w.out[s,f]
                if v is not None: assert w.id[v]==(P[j],(r,0,0,0))
                return v is not None
            for r in range(1,x[i]+1):
                mate=present(r); prev=present(r-1)
                signals+=int(mate)
                first+=int(prev and not mate)
                idle+=int(not prev)
                half+=.5*(int(not mate)+int(not prev))
    s=routing(x,E)
    assert sum(v is None for v in s.values())==idle
    assert len(s)==2*sum(x)+len(x)+signals+first+idle
    assert abs(half-sum(abs(x[i]-x[j])-.5*(x[i]!=x[j]) for i,j in E))<1e-12
    print(x,signals,first,idle,half,flush=True)
    return [''.join(map(str,x)),signals,first,idle,half]
if __name__=='__main__':
    with open('web.csv','x',newline='') as file:
        w=csv.writer(file);w.writerow('heights matched_ports first_unmatched deeper_unmatched idle_split'.split())
        for x in [(1,1,1,1,1,1,1),(2,2,2,2,2,2,2),(1,0,2,0,2,1,0),(2,1,0,3,1,2,1),(0,1,0,3,2,1,0),(3,0,2,0,2,0,2)]:
            w.writerow(check(x))
