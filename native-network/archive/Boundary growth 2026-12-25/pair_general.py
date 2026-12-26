"""Vary the local state weights. No equal-allocation assumption in the rank test."""
import csv,math,numpy as np
from pair_group import test
def w(r):
    def weight(x):
        return math.exp(.5*sum(math.lgamma(n+r)-math.lgamma(r)-math.lgamma(n+1) for n in x))
    return weight
def defects(weights):
    N=len(weights)-1;rows=[]
    for n in range(1,N+1):
        U=[];D=[]
        for i in range(n+1):
            up=np.zeros(N)
            for j in (i,n-i):
                if j:up[j-1]+=weights[j-1]/weights[j]
            U.append(up)
        for i in range(n):
            down=np.zeros(N)
            for j in (i,n-1-i):down[j]+=weights[j+1]/weights[j]
            D.append(down)
        rows.extend(np.array(U[1:])-U[0] if len(U)>1 else [])
        rows.extend(np.array(D[1:])-D[0] if len(D)>1 else [])
    spec=np.linalg.svd(rows,compute_uv=False)
    return np.linalg.matrix_rank(rows),spec[-1]
if __name__=='__main__':
    with open('pair_general.csv','x',newline='') as f:
        out=csv.writer(f);out.writerow('r blocks N link expected up down cv_limit'.split())
        for r in [.125,.5,1.,2.,7.,25.]:
            coef=lambda n:math.sqrt((n+1)*(n+r))
            rank,s=defects([w(r)([j]) for j in range(21)])
            print(r,rank,s)
            assert rank==19
            for m in (2,3,5):
                for n in [0,1,4,12]:
                    h,a,b=test(n,m,coef,w(r));reference=math.sqrt((n+1)*(n+r*m))
                    assert max(abs(h-reference),a,b)<1.e-10
                    out.writerow([r,m,n,h,reference,a,b,1/math.sqrt(m*r)])
        rank,s=defects([math.exp(-.01*j*j) for j in range(21)])
        print('Gaussian control',rank,s)
        assert rank==20
