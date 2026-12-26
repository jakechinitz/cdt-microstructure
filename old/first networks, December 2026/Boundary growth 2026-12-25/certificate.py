"""Independent, deliberately loose max path bound. No optimizer or exponentials."""
import numpy as np,csv,math
from math import log,cos,pi
with open('certificate.csv','x',newline='') as f:
    out=csv.writer(f);out.writerow('seed L T pair_lower relaxed_max_bound log10_upper'.split())
    for r in csv.DictReader(open('sign.csv')):
        seed,L,T,i,j=[int(r[k]) for k in ('seed','L','T','i','j')]
        alpha,beta=[round(float(r[k])) for k in ('alpha','beta')]
        assert alpha>=0
        g=np.load('joint_%s.npz'%seed)
        A=g['B']/(2*.9975)
        V=g['v'];logmu=np.log(np.maximum(1.e-9,np.gradient(np.sqrt(V))))
        M=(4/3)*L**4*math.sqrt(9/(24*pi))
        path=([i,j]*T)[:T]
        low=math.fsum(A[a,b]+logmu[a] for a,b in zip(path,path[1:]+path[:1]))-.5*((math.fsum(V[path])/M-1)/.003)**2
        assert abs(low-float(r['log_lower']))<1.e-6
        x=V[4:]/M;y=x-x[0]
        A=A[4:,4:];deg=np.isfinite(A).sum(1).max()
        A[~np.isfinite(A)]=-np.inf
        # Backward recursion. Free end, then charge for all possible paths.
        fmax=np.zeros(len(x))
        for t in reversed(range(T)):
            fmax=logmu[4:]+beta*x+alpha*y*(cos(2*pi*t/T)-.75*cos(pi/T))+(A+fmax[None,:]).max(1)
        upper=fmax.max()+log(T*len(x))+T*log(deg)-beta+.5*(beta*.003)**2
        print(seed,L,T,(upper-low)/log(10))
        out.writerow([seed,L,T,low,upper,(upper-low)/log(10)])
