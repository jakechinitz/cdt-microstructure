"""Part of H|psi> orthogonal to every permutation symmetric collective solver."""
import numpy as np,csv
from shell import K,sigma
def compute(B,z,r):
    x=np.arange(101,dtype=float)
    p=np.exp(-.5*((x-K)/sigma)**2);p/=sum(p)
    h=1/(1+.5*z)
    a=np.sqrt(np.r_[p[1:],0]/p);b=np.sqrt(np.r_[0,p[:-1]]/p)
    f=-2*r*(x+1)+h*((x+1)*a+x*b)
    e=.5*h*(np.minimum(x[:,None]+1,x)*a[:,None]+np.minimum(x[:,None],x)*b[:,None])
    e=e+e.T;g=e@p
    single=f-p@f+z*(g-p@g)
    two=e-g[:,None]-g[None,:]+p@g
    var1=B*(p@single**2)
    var2=B*z*.5*(p@two**2@p)
    leak=var2*(1-z/(B-1))
    return [B,z,r,var1,var2,var1+var2,leak,leak/(var1+var2)]
def small():
    # Independently enumerate a 4-cycle on a finite local space.
    from itertools import product,permutations
    x=np.arange(5)
    p=np.array([.04,.19,.31,.32,.14])
    h=.5
    a=np.sqrt(np.r_[p[1:],0]/p);b=np.sqrt(np.r_[0,p[:-1]]/p)
    e=.5*h*(np.minimum(x[:,None]+1,x)*a[:,None]+np.minimum(x[:,None],x)*b[:,None])
    e=e+e.T;g=e@p
    two=e-g[:,None]-g[None,:]+p@g
    values=list(product(x,repeat=4))
    v=lambda arr:sum(e[i,j] for i,j in zip(arr,arr[1:]+arr[:1]))
    result=sum(np.prod(p[list(q)])*(v(q)-np.mean([v(a) for a in permutations(q)]))**2 for q in values)
    assert abs(result-4*(p@two**2@p)/3)<1e-12
if __name__=='__main__':
    small()
    with open('leak.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('B z r single pair variance outside_fractional_subspace_abs fraction'.split())
        for B,z in [(2,1),(27,6)]:
            for r in [.99,.85,1.]:
                row=compute(B,z,r);w.writerow(row);print(row)
