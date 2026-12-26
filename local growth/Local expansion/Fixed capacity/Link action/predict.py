from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from moving import *
def out(tag):
    d=here/datetime.now().strftime(tag+'_%Y%m%d_%H%M%S_%f')
    d.mkdir();print(d.name,flush=True);return d
def stairs(m,k0,n,ref):
    assert n%m==0
    d,k=run(m,k0,T=.5)
    ids=np.indices((n,)*3).reshape(3,-1).T
    x=(ids+.5)/n
    region=(ids//(n//m)).T
    q,p=start(x).reshape((2,n,n,n))
    def step(a):
        la=lap(a)
        p[:]-=.00125*(lap(a*q)+a*lap(q)-q*la)
        q[:]+=.005*p/a**3
        p[:]-=.00125*(lap(a*q)+a*lap(q)-q*la)
    rows=[]
    for i in range(51):
        a=k[i][tuple(region)].reshape(q.shape)/k0
        if i:step(a)
        if i%25==0 and i:
            y=map_coordinates(ref[i//25,2],x.T*ref.shape[-1],order=3,mode='grid-wrap').reshape(q.shape)
            rows.append(np.sqrt(np.sum(a**3*(q-y)**2)/np.sum(a**3*y*y)))
        if i<50:step(a)
    return dict(m=m,k=k0,sites=d['rows'][-1]['sites'],errors=rows)
if __name__=='__main__':
    o=out('pred');ref=np.load(spec)['ref']
    for m,k in [(4,7),(5,6),(6,5),(5,7),(6,6),(7,5),(6,7),(8,5),(8,4)]:
        d=stairs(m,k,m*round(36/m),ref)
        print(d,flush=True);save(o/f'p{m}_{k}.json',d)
