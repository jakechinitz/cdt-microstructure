"""Assemble before continuing. Exact polynomials, not fits. Check a second subdivision with timelike hinges."""
from patch_exact import *
import csv
def verify(D,den,g,name):
    Z,rank=checks(D)
    err=Z-8*den*target(None,g)
    assert not np.any(err),np.count_nonzero(err)
    print(name,'terms',len(D),'optical rank',rank,'identically zero residuals',err.size,flush=True)
def symmetric():
    r=s.symbols('r')
    K=hessian(r)
    # Common denominator of each unassembled entry, with a constant integer absorbed later.
    c=(2*r+1)*(3*r+1)*(4*r+1)
    M=K.applyfunc(lambda a:s.cancel(c*a))
    degree=max(s.degree(a,r) for a in M)
    print('degree',degree,'individual entries with a simple pole',sum(x.subs(r,-s.Rational(1,3))!=0 for x in M))
    terms=defaultdict(lambda:0)
    for n in range(degree+1):
        A=M.applyfunc(lambda x:x.expand().coeff(r,n))
        X,den=assemble(A)
        for key,t in X.items():terms[key]+=s.Rational(t,den)*r**n
    limit=-s.Rational(1,3)
    assert all(y.subs(r,limit)==0 for y in terms.values())
    rem={x:s.factor(y/c) for x,y in terms.items() if y!=0}
    print('assembled denominators',set(map(s.denom,rem.values())),flush=True)
    with open(here/'angle_stencil.csv','w',newline='') as f:
        out=csv.writer(f);out.writerow(['first_mask','second_mask','dx0','dx1','dx2','dx3','K_over_sqrt_det','euclidean','lorentzian'])
        for (i,j,z),w in sorted(rem.items()):
            out.writerow([i,j,*z,str(w),w.subs(r,-s.Rational(1,6)),w.subs(r,limit)])
    # Prove leading coefficient and both Ward checks identically in r.
    # Multiply by common P so every entry of K and every contraction of three inverses is polynomial.
    P=(2*r+1)*(4*r+1)**3
    polys={x:s.cancel(w*P) for x,w in rem.items()}
    bound=max(4,max(s.degree(w,r) for w in polys.values()))
    print('cleared degree bound',bound)
    for u in list(range(bound+1))+[-s.Rational(1,6),limit]:
        tmp={x:w.subs(r,u) for x,w in rem.items() if w.subs(r,u)!=0}
        denom=reduce(s.ilcm,[x.q for x in tmp.values()],1)
        D={x:int(y*denom) for x,y in tmp.items()}
        verify(D,int(denom),s.eye(4)+u*s.ones(4),'r='+str(u))
def alternate():
    # Same event lattice. Columns are grouped paths ordered toward the future.
    P=s.ones(4)
    for i in range(3):P[i,i+1]+=1
    assert abs(P.det())==1
    for z in [-s.Rational(1,3),-s.Rational(1,6)]:
        m=P.T*(s.eye(4)+z*s.ones(4))*P
        if z==-s.Rational(1,3):
            assert max(m)<0
        table={};blocks=[]
        for p in orders:
            a=m.extract(list(p),list(p))
            if tuple(a) not in table:table[tuple(a)]=hessian(None,a)
            blocks.append(table[tuple(a)])
        D,den=assemble(blocks)
        verify(D,den,m,'second basis '+str(z))
if __name__=='__main__':symmetric();alternate()
