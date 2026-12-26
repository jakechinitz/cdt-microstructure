from slopes import *
from itertools import product
allaxes=[v for v in product([-1,0,1],repeat=3) if next((x for x in v if x),0)==1]
if __name__=='__main__':
    out=folder('holdout')
    t=Moment(kind='delta')
    for n in (30,45,60):
        v=[Beam(t,ax,n).solve() for ax in allaxes]
        print(n,len(v),max(z['end'] for z in v),max(z['peak'] for z in v),[z['axis'] for z in v if z['end']>.05],flush=True)
        save(out/f'n{n}.json',v)
