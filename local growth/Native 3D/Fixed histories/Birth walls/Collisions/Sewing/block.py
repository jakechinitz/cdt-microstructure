"""Recover the actual regular ends from the primitive arrows in a birth history."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from shape import *
import math
def shift(x,i,n=1):return tuple(s+n*(j==i) for j,s in enumerate(x))
class Block:
    def __init__(self,n,spots,T):
        self.n=n;self.m=n+len(spots);self.spots=spots
        w=History(n,T,spots)
        self.w=w;self.t=t=w.ticks()
        self.out=w.arrows;self.pred={(b,i):a for (a,i),b in w.arrows.items()}
        assert len(self.pred)==len(self.out)
        self.at=at=defaultdict(list)
        for v in t:at[t[v]].append(v)
        self.pole=w.ids[spots[0],zero]
        self.birth=t[self.pole]
        self.missing=Counter(t[v] for v in t if t[v]>0 for i in I if (v,i) not in self.pred)
        self.skip=Counter(t[v] for (v,i),u in self.out.items() if t[u]-t[v]>1)
        self.last=max(max(self.missing),max(self.skip))
        assert sum(self.missing.values())==4*(self.m**3-n**3)
        self.end=max(self.last,max(t[u] for (v,i),u in self.out.items() if t[u]-t[v]>1))+2
        self.degree=Counter(t[f[0]] for f,p in w.P)
        assert self.end+5<T
        for l in range(self.end,self.end+4):
            assert len(at[l])==self.m**3 and self.degree[l]==24*self.m**3
        # Axis charts by integration across arrows. The late zero is fixed below
        # by the vertex reached along equal steps in every direction from the pole.
        q=self.pole
        j=0
        while t[q]<self.end:
            for i in I:q=self.out[q,i]
            j+=1
        self.ref=q
        if len(spots)==1:
            for p in perms:
                a=self.pole
                for i in p*j:a=self.out[a,i]
                assert a==q
        self.chart=c={q:zero}
        todo=[q]
        for v in todo:
            for i in I:
                for s,d in ((-1,self.pred),(1,self.out)):
                    u=d.get((v,i))
                    if u is None or not self.end<=t[u]<T:continue
                    assert t[u]-t[v]==s
                    a=tuple(x%self.m for x in shift(c[v],i,s))
                    if u in c:assert c[u]==a
                    else:c[u]=a;todo.append(u)
        for l in range(self.end,T):
            assert len(set(c[v] for v in at[l]))==self.m**3
        self.origin=t[q]%self.m
        # The through wires are those traceable back to the entire old slice.
        self.active=[]
        for i in I:
            tags={}
            for v in at[self.end]:
                key=tuple(x for j,x in enumerate(c[v]) if i!=j)
                a=v
                while (a,i) in self.pred:a=self.pred[a,i]
                if t[a]==0:tags[key]=a
            assert len(tags)==n**3
            self.active.append(tags)
    def info(self):
        def absent(i):
            return [sorted(set(range(self.m))-{x[j] for x in self.active[i]}) for j in range(3)]
        return dict(n=self.n,m=self.m,end=self.end,missing=dict(self.missing),skip=dict(self.skip),ref=self.chart[self.ref],origin=self.origin,ref_tick=self.t[self.ref],absent=[absent(i) for i in I])
if __name__=='__main__':
    for n in [3,4,5]:
        b=Block(n,[(0,0,0,8)],35)
        print(b.info())
