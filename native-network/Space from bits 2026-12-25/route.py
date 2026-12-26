# momentum handed from cell to cell along any route: sum of (step) x (momentum carried)
import numpy as np
rng=np.random.default_rng(2);R=np.array([12.,0,0]);p=np.array([-1.,0,0])
for wander in (0,1,3):
    T=np.zeros((3,3));N=400
    for _ in range(N):
        s=rng.normal(size=(40,3))*wander;s+=(R-s.sum(0))/40
        T+=np.einsum('ki,j->ij',s,p)/N
    print('detours %d: along-along %.3f, all other parts %.1e (needed -12 and 0)'%(wander,T[0,0],np.abs(T-np.diag([T[0,0],0,0])).max()))
