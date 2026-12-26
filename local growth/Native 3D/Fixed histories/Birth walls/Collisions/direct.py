"""Build the cells of the whole birth set in a single pass, using directed slot order."""
from collections import defaultdict,Counter
from itertools import product,permutations,combinations
from functools import lru_cache
from math import prod
import json
I=range(4);perms=list(permutations(I))
zero=(0,0,0,0)
def inc(x,i):return x[:i]+(x[i]+1,)+x[i+1:]
class History:
    def __init__(self,n,T,births):
        self.n=n;self.T=T
        # Birth anchors are three cyclic labels and the tick on the original web.
        B=[u[:3]+((u[3]-sum(u[:3]))%n,u[3]) for u in births]
        @lru_cache(None)
        def heights(x):
            labels=x[:3]+((x[3]-sum(x[:3]))%n,)
            h=[0]*4
            for b in B:
                d=tuple((a-z)%n for a,z in zip(labels,b))
                if sum(d)<=x[3]-b[4]:
                    for i in I:h[i]+=int(d[i]==0)
            return tuple(h)
        def move(x,i):
            if i==3:return x[:3]+(x[3]+1,)
            return x[:i]+((x[i]+1)%n,)+x[i+1:3]+(x[3]+1,)
        ids={};pts=[]
        def vid(x,r):
            k=x,r
            if k not in ids:ids[k]=len(ids);pts.append(k)
            return ids[k]
        self.P=[];self.lost=[]
        for t in range(T):
            for s in product(range(n),repeat=3):
                x=s+(t,)
                H=heights(x)
                endpoint=x
                for i in I:endpoint=move(endpoint,i)
                m=tuple(heights(tuple((endpoint[k]-(k==j))%n for k in range(3))+(t+3,))[j] for j in I)
                # indices 0 through m are positions on the original, m+1 is the next label
                nodes={}
                for a in product(*(range(v+2) for v in m)):
                    z=x
                    for i in I:
                        if a[i]>m[i]:z=move(z,i)
                    h=heights(z)
                    r=tuple(min(a[i],h[i]) if a[i]<=m[i] else 0 for i in I)
                    nodes[a]=vid(z,r)
                for r in product(*(range(v+1) for v in m)):
                    for perm in perms:
                        a=r;v=[nodes[a]]
                        for i in perm:
                            a=inc(a,i);y=nodes[a]
                            if v[-1]==y:break
                            v.append(y)
                        if len(v)==5:self.P.append((tuple(v),perm))
        self.ids=ids;self.pts=pts
        self.arrows={}
        for a,(x,r) in enumerate(pts):
            h=heights(x)
            for i in I:
                key=(x,inc(r,i)) if r[i]<h[i] else (move(x,i),r[:i]+(0,)+r[i+1:])
                if key in ids:self.arrows[a,i]=ids[key]
        self.t={};self.hs=heights
    def ticks(self):
        if not self.t:
            t={v:x[3]+sum(r) for v,(x,r) in enumerate(self.pts)}
            for v in sorted(t,key=lambda v:(self.pts[v][0][3],sum(self.pts[v][1]))):
                for i in I:
                    w=self.arrows.get((v,i))
                    if w is not None:t[w]=max(t[w],t[v]+1)
            self.t=t
        return self.t
    def verify(self):
        t=self.ticks()
        W=Counter();E=set();order=0;vol=0;cnt=Counter()
        for v,p in self.P:
            if any(t[a]>=t[b] for a,b in zip(v,v[1:])):order+=1
            E.update(zip(v,v[1:]))
            for i in range(5):W[v[:i]+v[i+1:]]+=1
        out=defaultdict(set)
        for (a,i),b in self.arrows.items():out[a].add(b)
        bad=0
        for a,b in E:
            if b in out[a]:continue
            seen={a};todo=[a]
            while todo and b not in seen:
                x=todo.pop()
                for y in out[x]:
                    if t[y]<=t[b] and y not in seen:todo.append(y);seen.add(y)
            if b not in seen:bad+=1
        excess=sum(c>2 for c in W.values())
        holes=sum(c!=2 and min(self.pts[z][0][3] for z in f)>=4 and max(self.pts[z][0][3] for z in f)<self.T for f,c in W.items())
        absent=sum((a,b) not in E and 4<=self.pts[a][0][3]<self.T for (a,i),b in self.arrows.items())
        return dict(pieces=len(self.P),bad_order=order,overfull=excess,holes=holes,missing=absent,wrong=bad,peakspan=max(t[v[-1]]-t[v[0]] for v,p in self.P),profile=[Counter(t.values())[j] for j in range(6,self.T)])
if __name__=='__main__':
    o=(0,0,0,8)
    for add in [[],[o], [o,(2,1,3,11)],[o,(1,0,0,9)],[o,o]]:
        w=History(4,29,add)
        print(add,w.verify(),flush=True)
