import numpy as np,time
from scipy.linalg import eigh_tridiagonal
t0=time.time();rng=np.random.default_rng(11)
def run(q,b,d,D=12,cs=(2,3,4,5)):
    w=np.sqrt(4-q*q);amp=4/w**2;ev=amp*np.sinh(np.array(cs)/2)**2;N=int(min(2600,12*ev[-1]+200));k=np.arange(N);o=[]
    for _ in range(D):
        J=(k+1.)*(1+d*rng.uniform(-1,1,N)/(k+1.)**b);e,Q=eigh_tridiagonal(q*k.astype(float),-J[:-1]);o.append([(abs(Q@(np.exp(-1j*e*c/w)*Q[0]))**2)@k for c in cs])
    o=np.array(o)/ev;m=o.mean(0);ra=1+np.log(m[-1]/m[-2]);print('q %.2f b %.1f d %.2f: added/even at wt %s: %s  (spread at end %.2f) | late rate %.2f of even | N %d %.0fs'%(q,b,d,cs,np.round(m,2).tolist(),o[:,-1].std(),ra,N,time.time()-t0),flush=True)
for q,cs in ((-1.7,(2,3,4,5)),(-1.95,(2,3,3.8,4.8)[:3]+(4.8,))):
    for b in (0,.3,.5,.8): run(q,b,.3,cs=cs)
    for d in (.15,.6): run(q,.5,d,cs=cs)
