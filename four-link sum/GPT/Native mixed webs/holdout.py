from native import *
from junction import analyze
from stencil import cost
from cost2 import Web as One,bend2
from concurrent.futures import ProcessPoolExecutor
def evaluate(arg):
    kind,R,S=arg
    if kind=='sheet':
        w=One('plain','mirror',1,cells=S,R=R); P=w.pieces()
        a,b=w.isok(P)
        y={i for i,v in enumerate(w.id) if v[0]=='y'}
        walls=collections.Counter(f for p in P for f in comb(p,4))
        edges=set(f for p in P for f in comb(p,2))
        bad=int((~(a&b)).sum())+sum(v>2 or v==1 and y.intersection(f)!=set() for f,v in walls.items())
        bad+=sum(tuple(sorted((i,j))) not in edges for (i,f),j in w.out.items() if j is not None and (i in y or j in y))
        c=bend2(w,P,S,0)[0] if not bad else None
    else:
        patches=[(0,[(0,)+s for s in S])] if kind=='replica' else [(0,[O]),(1,[S])]
        w=Web(patches,R,missing_corner=True);P=w.pieces();a,b=w.isok(P)
        bad=int((~(a&b)).sum());c=None
        if not bad:c=analyze(w,P,P)['cost']
    pred=cost(S) if kind!='cross' else 2*.5383334974014
    return dict(kind=kind,R=R,sites=str(S),bad=bad,C=c,pred=pred,delta=c-pred if c is not None else None)
if __name__=='__main__':
    rng=np.random.default_rng(2626);sets=[]
    for shape in [(3,2,2),(3,3,3)]:
        sites=list(itertools.product(*map(range,shape)))
        for rate in [.3,.5,.7,1.]:
            sets.append([p for p in sites if rng.random()<rate])
    run=[(kind,R,S) for S in sets for R in [3.4,4.] for kind in ['sheet','replica']]
    run.extend(('cross',R,tuple((m*e[f]).tolist())) for m in [0,1,2,3] for f in (range(3) if m else [0]) for R in [3.4,4.])
    with open('holdout.csv','x',newline='') as out,ProcessPoolExecutor(max_workers=3) as pool:
        for z in pool.map(evaluate,run):
            if out.tell()==0:writer=csv.DictWriter(out,fieldnames=z);writer.writeheader()
            writer.writerow(z);out.flush();print(z['kind'],z['R'],z['bad'],z['delta'],flush=True)
