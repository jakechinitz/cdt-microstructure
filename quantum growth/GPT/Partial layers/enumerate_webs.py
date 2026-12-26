from cost2 import Web,bend2
from itertools import product,combinations
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
import time,sys,csv
sites=list(product(range(2),repeat=3))
def calc(arg):
    m,R=arg
    cells=[p for i,p in enumerate(sites) if m>>i&1]
    if not m: return dict(mask=0,R=R,n=0,bad=0,miss=0,maxin=4,maxout=4,wall=0,cost=0,far=0,bent=0,pieces=0,flux=0)
    w=Web('plain','mirror',1,cells=cells,R=R)
    P=w.pieces()
    a,b=w.isok(P)
    bad=int((~(a&b)).sum())
    Y=[i for i,v in enumerate(w.id) if v[0]=='y']
    assert len(Y)==len(cells) and all(w.tick[i]==w.lab[i] for i in Y)
    ed={q for p in P for q in combinations(p,2)}
    miss=sum((min(i,j),max(i,j)) not in ed for (i,f),j in w.out.items() if j is not None and (i in Y or j in Y or (w.rad[i]<w.R-2. and w.rad[j]<w.R-1.3)))
    wall=Counter(q for p in P for q in combinations(p,4))
    problems=sum(v>2 or (v==1 and any(i in Y for i in q)) for q,v in wall.items())
    cost,far,bent=bend2(w,P,cells,0) if not bad else (float('nan'),0,0)
    return dict(mask=m,R=R,n=len(Y),bad=bad,miss=miss,maxin=max(map(len,w.pv.values())),maxout=max(map(len,w.nb)),wall=problems,cost=cost,far=far,bent=bent,pieces=len(P),flux=sum(len(w.nb[i])-1 for i in Y))
if __name__=='__main__':
    t=time.time()
    mode=sys.argv[1]
    jobs={'main':[(m,3.3) for m in range(256)],'wide':[(m,4.0) for m in [1,3,6,7,15,22,23,24,60,90,105,126,129,150,165,195,231,254,255]]}
    if mode=='bench':
        for m in [1,6,105,255]:print(calc((m,3.3)),round(time.time()-t,2),flush=True)
    else:
        with open(mode+'.csv','x',newline='') as f,ProcessPoolExecutor(max_workers=2) as pool:
            for k,row in enumerate(pool.map(calc,jobs[mode])):
                if not k:
                    writer=csv.DictWriter(f,fieldnames=row)
                    writer.writeheader()
                writer.writerow(row)
                f.flush()
                if k%32==0:print(k,round(time.time()-t,2),flush=True)
        print('done',time.time()-t)
