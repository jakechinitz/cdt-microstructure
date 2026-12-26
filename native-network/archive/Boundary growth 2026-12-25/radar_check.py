"""First passage for Claude's discrete inward-copy process."""
import numpy as np,csv
from scipy.stats import binom
from scipy.special import ndtr
def solve(h):
    K=int(np.ceil(3/h));k=int(np.ceil(1.5/h));alpha=.75
    assert (1-h+h*alpha)**k<alpha
    # D[x] = P(starting x reaches x-1 before reaching K). d[K] = 0.
    J=np.arange(61);A=binom.pmf(J[None,:],np.arange(K)[:,None],h)
    D=np.zeros(K+len(J))
    for x in range(K-1,0,-1):
        s=A[x,1:]@np.cumprod(np.r_[1.,D[x+1:x+len(J)-1]])
        D[x]=A[x,0]/(1-s)
    p=np.r_[1.,np.cumprod(D[1:K]),np.zeros(len(J))]
    residual=max(abs(A[x]@p[x+J-1]-p[x]) for x in range(1,K))
    assert residual<1.e-10
    return p[:K],alpha**(K-k),residual
if __name__=='__main__':
    with open('radar_check.csv','x',newline='') as file:
        w=csv.writer(file);w.writerow('h x hx return_probability normal_limit upper_boundary_error residual'.split())
        for h in [.02,.01,.004,.0015,.001,.00025]:
            p,e,r=solve(h)
            choices=np.rint(np.array([.8,.9,.95,1,1.05,1.1,1.2])/h).astype(int)
            for x in choices:w.writerow([h,x,h*x,p[x],ndtr((1-x*h)*np.sqrt(2/h)),e,r])
            print(h,np.round(p[choices],7),e,r)
