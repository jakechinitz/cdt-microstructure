from dynamics import exact
from mesh import base,measure
import numpy as np,csv
def run(w,q):
    j=24
    ref=list(csv.DictReader(open('pair.csv')))
    for r in [1.,.85,.99]:
        if r==1: small=exact(48,r,320)
        t,x,y,P,obs=exact(48,r,448,True)
        if r==1:
            assert np.max(abs(small[:,0]/obs[:,0]-1))<.01
        else:
            assert np.max(abs(obs[:,0]-[float(a['exact']) for a in ref if float(a['r'])==r and int(a['N'])==448]))<1e-7
        for time,(v,sd,edge) in zip(t,obs):
            q.writerow([r,time,v,sd,edge,small[round(time*4),0] if r==1 else None])
        if r<1: assert np.max(abs(P[0]-p0))<1e-12
        else:p0=P[0]
        for idx in (0,len(t)//2,len(t)-1):
            samples=np.searchsorted(P[idx].cumsum(),(np.arange(j)+np.random.default_rng(6360).random(j))/j)
            for i,b in enumerate(samples):
                seed=14568+i
                k,l=1+x[b],1+y[b]
                rng=np.random.default_rng(seed)
                pts=rng.random((max(k,l),2,3))
                pts[:,0,0]*=.5
                pts[:,1,0]=.5+.5*pts[:,1,0]
                pts=pts[np.arange(max(k,l))[:,None]<np.array([k,l])]
                tri,offset=base(pts)[:2]
                w.writerow([r,t[idx],seed,k,l,*measure(pts,tri,offset,seed)])
            print(r,t[idx],obs[idx],flush=True)
if __name__=='__main__':
    with open('pairmesh.csv','x',newline='') as a,open('exact.csv','x',newline='') as b:
        w=csv.writer(a);q=csv.writer(b)
        w.writerow('r t seed k1 k2 vertices tetra hops diffusion anisotropy hub residual ball2 ball4 ball8 L1 L2 L3'.split())
        q.writerow('r t mean sd edge small'.split())
        run(w,q)
