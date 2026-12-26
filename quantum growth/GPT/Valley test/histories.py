"""Directed one-family thread, with consecutive anchors joined by ports 1,2,3."""
from corner import Web,audit
from multi import *
import csv
def h(i):return (int(i),0,0,0)
def u(i):return (0,(i+2)//3,(i+1)//3,i//3)
def build(ns,slots,R=3.4):
    patches=[(0,[u(i)]) for i,n in enumerate(ns) for j in range(n)]
    routes={}
    for j,(a,b) in enumerate(zip(ns,ns[1:])):
        assert abs(a-b)<=1
        f=j%3+1
        for v in range(1,a+1):
            slot=slots[j]
            w=v if a==b else v+(v>=slot) if a<b else (v-(v>slot) if v!=slot else None)
            routes[u(j),h(v),f]=(u(j+1),h(w)) if w is not None else None
    z=Web(patches,R,routes=routes)
    assert max(map(len,z.pv.values()))<=4 and max(map(len,z.nb))<=4
    assert all(z.tick[a]<z.tick[b] for (a,f),b in z.out.items() if b is not None)
    return z
def row(ns,slots,R):
    w=build(ns,slots,R)
    P=w.pieces()
    r=audit(w,P)
    even=[(a,f,b) for (a,f),b in w.out.items() if b is not None and w.id[a][1]!=h(0) and f!=0]
    gaps=[w.tick[b]-w.tick[a] for a,f,b in even]
    tie=0
    for p,q in set(k for s in P for k in itertools.combinations(s,2)):
        if w.tick[p]>w.tick[q]:p,q=q,p
        ways=w.fwd(p).get(q) or w.ways(p,q,True)
        if ways and len(ways)>1:tie+=1
    return dict(ns=''.join(map(str,ns)),slots=''.join(map(str,slots)),R=R,lag=max(gaps,default=0),
                ties=tie,**r)
if __name__=='__main__':
    mode=sys.argv[1]
    with open(mode+'.csv','x',newline='') as o:
        sets={'short':['12','21','121','122','112'],'long':['1122','1221','11211'],'wider':['12','121']}
        for t in sets[mode]:
            ns=tuple(map(int,t))
            for slots in itertools.product(*[(0,) if a==b else (2,1) for a,b in zip(ns,ns[1:])]):
                a=row(ns,slots,4.0 if mode=='wider' else 3.4)
                if o.tell()==0:
                    w=csv.DictWriter(o,fieldnames=a)
                    w.writeheader()
                w.writerow(a);o.flush()
                print(*a.values(),flush=True)
