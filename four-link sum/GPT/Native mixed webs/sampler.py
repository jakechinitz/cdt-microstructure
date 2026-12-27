"""Exact weights and independent Metropolis chains on truncated native event graphs."""
import numba
from ideals import *
from stencil import C,design,g
@numba.njit
def sample(to,acc,init,seed):
    np.random.seed(seed);state=init
    counts=np.zeros(len(to),np.int64)
    for t in range(-20000,3500000):
        if np.random.rand()<.8:
            q=np.random.randint(to.shape[1])
            if np.random.rand()<acc[state,q]:state=to[state,q]
        if t>=0:counts[state]+=1
    return counts/counts.sum()
def groups():
    wide={}
    for row in csv.DictReader(open('ideal.csv')):
        if row['R']!='4.0' or not row['cost']:continue
        S=tuple(map(int,row['S'].split('.'))) if row['S']!='-' else ()
        wide[S]=float(row['cost'])
    if Path('pair.json').exists():
        pair=json.load(open('pair.json'))
        if pair['wide']:wide[(1,2,3)]=pair['wide']['cost']
    arms={S:c for S,c in wide.items() if all(x in (1,2,4,8) for x in S)}
    alt=arms.copy()
    for z in csv.DictReader(open('interior.csv')):
        S=tuple(map(int,z['S'].split('.')))
        if S in arms and z['R']=='4.0':alt[S]=float(z['cost'])
    assert len([s for s in arms if arms[s]!=alt[s]])==3
    for label,A in [('arms',arms),('other',alt),('extended',wide)]:
        table={s:(v,len(orbit(S))) for S,v in A.items() for s in orbit(S)}
        yield label,table,sorted(set.union(*map(set,table)))
    for name,cs in [('cube',C),('cube_old',design@g)]:
        yield name,{tuple(i for i in range(8) if m>>i&1):(x,1) for m,x in enumerate(cs)},list(range(8))
def run():
    k=0;maxerr=0
    with open('sampler.csv','x',newline='') as out,open('weights.csv','x',newline='') as full:
        for name,A,moves in groups():
            keys=sorted(A,key=lambda s:(len(s),s));ix={s:i for i,s in enumerate(keys)}
            N=np.array(list(map(len,keys)))
            cost,mult=np.array([A[s] for s in keys]).T
            to=np.array([[ix.get(tuple(sorted(set(s)^{b})),ix[s]) for b in moves] for s in keys])
            assert np.all(to[to,np.arange(len(moves))]==np.arange(len(keys))[:,None])
            seen={0}
            for i in range(len(keys)):seen.update(to[list(seen)].ravel())
            assert len(seen)==len(keys)
            for quotient in ([0] if name.startswith('cube') else [0,1]):
                for beta in [0.,.0459,.0768]:
                    weights=np.exp(beta*cost)/mult**quotient
                    p=weights/weights.sum()
                    acc=np.minimum(1,p[to]/p[:,None])
                    flux=acc*p[:,None]*.8/len(moves)
                    error=abs(flux-flux[to,np.arange(len(moves))]).max()
                    tv=[]
                    for init in [0,len(keys)-1]:
                        actual=sample(to,acc,init,260000+k);k+=1
                        tv.append(.5*abs(actual-p).sum())
                    maxerr=max(maxerr,*tv)
                    mean=N@p
                    row=dict(model=name,quotient=quotient,beta=beta,states=len(keys),edges=int((to!=np.arange(len(keys))[:,None]).sum()//2),mean=mean,sd=np.sqrt((N-mean)**2@p),flux=error,empty_tv=tv[0],full_tv=tv[1])
                    if not out.tell():wr=csv.DictWriter(out,fieldnames=row);wr.writeheader()
                    wr.writerow(row);out.flush()
                    for i,s in enumerate(keys):
                        rec=dict(model=name,quotient=quotient,beta=beta,state='.'.join(map(str,s)) or '-',n=len(s),C=cost[i],prob=p[i],conditional=p[i]/sum(p[N==len(s)]))
                        if not full.tell():fw=csv.DictWriter(full,fieldnames=rec);fw.writeheader()
                        fw.writerow(rec)
                    assert error<1e-12
                    print(name,quotient,beta,len(keys),round(mean,6),round(max(tv),6),flush=True)
    assert maxerr<.02
if __name__=='__main__':run()
