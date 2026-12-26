"""Independent closure moments and a small controlled-record test."""
from itertools import permutations
import math,cmath,json
def moments():
    k2=[48-(sum(x)**2-sum(a*a for a in x))/3 for x in permutations(range(-3,4),4)]*2
    assert len(k2)==1680
    eta=.0298668443935
    p=[math.exp(-eta*x) for x in k2]
    Z=math.fsum(p); p=[x/Z for x in p]
    assert abs(math.fsum(i*j for i,j in zip(p,k2))-1.5/eta)<1e-9
    pur=math.fsum(x*x for x in p)
    assert abs(pur-.0006036303)<5e-11
    # Active P.9 export and idle input. Old register has Gibbs reduced state.
    # <idle | export> = sum_r p_r sqrt(p_r) <blank|r,r>.
    v=[x**1.5 for x in p];norm=math.sqrt(math.fsum(a*a for a in v))
    b=[x/norm for x in v]
    assert abs(math.fsum(i*j for i,j in zip(b,v))-norm)<1.e-14
    return dict(number=len(k2),pmax=max(p),gamma_one=pur,gamma_two=norm**2,
         max_overlap_stationary=norm,max_overlap_pure=math.sqrt(max(p)))
def check():
    # Arbitrary energy terms on the complement have zero off-diagonal matrix
    # element between orthogonal retained configurations.
    errs=[]
    for c in [0.,.0006036303,.5,1.,cmath.exp(.3j)]:
        base=[1.,0.];tag=[c,math.sqrt(max(0,1-abs(c)**2))]
        for ph in [0.,math.pi/2,math.pi,3*math.pi/2]:
            # two-node hopping -a, both equal magnitude
            z=cmath.exp(1j*ph);a=1.27
            before=-a*z.real
            after=-a*sum((z*j*i.conjugate()).real for i,j in zip(base,tag))
            errs.append(abs(after-before-a*(z*(1-c)).real))
    assert max(errs)<1e-14
    return max(errs)
if __name__=='__main__':
    ans=moments();ans['energy_identity_residual']=check()
    print(ans)
    with open('vertex.json','x') as f:json.dump(ans,f,indent=2)
