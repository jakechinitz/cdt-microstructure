from valley import *
from functools import lru_cache
@lru_cache(None)
def data(stem):
    z=json.loads(Path(stem+'.json').read_text())
    w=build_web(z['code'],z['R'])
    Q=[tuple(x) for x in z['Q']]
    return w,Q,z['metric']
def boundary(w,Q):
    y,s=faces(w.X,Q)
    b=collections.Counter()
    for x,sign in zip(y.tolist(),s):
        b[tuple(x)]+=int(sign)
    b={f:v for f,v in b.items() if v}
    def names(x):return tuple(w.id[i] for i in x)
    F={names(x):s for x,s in b.items()}
    T={w.id[i]:w.tick[i] for x in b for i in x}
    L={names(e):w.sp(*e) for e in set(e for x in b for e in itertools.combinations(x,2))}
    return F,T,L
@lru_cache(None)
def lookup(stem):
    w,Q,r=data(stem)
    return boundary(w,Q),r
def cmp(st,rt):
    (f,t,l),r=lookup(st);(F,T,L),u=lookup(rt)
    overlap=l.keys()&L.keys()
    delta=r['total']-u['total']
    return dict(valley=st,peak=rt,walls=len(f),wall_diff=len(f.items()^F.items()),tick_diff=len(t.items()^T.items()),length_diff=sum(abs(l[k]-L[k])>1e-8 for k in overlap),dC=delta,dV=r['volume']-u['volume'],logratio=.0459*delta,eta=np.tanh(.0459*delta/2))
if __name__=='__main__':
    tag=sys.argv[1]
    rows=[]
    for a,b in [('1111','1201'),('2110','2200'),('2111','2201')]:
        for x,y in itertools.product(sorted(Path().glob(a+'_*.json')),sorted(Path().glob(b+'_*.json'))):
            if x.stem.split('_')[-1]!=y.stem.split('_')[-1]:continue
            r=cmp(x.stem,y.stem)
            print(*r.values(),flush=True)
            rows.append(r)
    with open(tag+'.csv','x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
