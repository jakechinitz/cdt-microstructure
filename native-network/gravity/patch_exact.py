"""Exact second variation of a four-link event patch. No sampling or field evolution."""
from pathlib import Path
from itertools import combinations,permutations
from collections import defaultdict,Counter
from functools import reduce
import sympy as s
import numpy as np
here=Path(__file__).resolve().parent
axes=range(4);corners=range(5)
pairs=list(combinations(corners,2))
modes=[(i,i) for i in axes]+list(combinations(axes,2))
orders=list(permutations(axes))
def bits(m):return tuple((m>>i)&1 for i in axes)
def dyad(m):
    d=bits(m)
    return [d[i]*d[j]*(1+(i!=j)) for i,j in modes]
def paths(perm):
    y=[0]
    for j in perm:y.append(y[-1]+(1<<j))
    return y
def components(i,j):
    x=s.zeros(4);x[i,j]=1;x[j,i]=1
    return x
units=[components(i,j) for i,j in modes]
def invlen():
    # reference simplex metric components from its ten squared-edge lengths
    z=paths(range(4))
    return s.Matrix([dyad(z[i]^z[j]) for i,j in pairs]).inv()
def hessian(r,metric=None):
    g=s.eye(4)+r*s.ones(4) if metric is None else metric
    gi=g.inv()
    N=s.Matrix([[-1,0,0,0],[1,-1,0,0],[0,1,-1,0],[0,0,1,-1],[0,0,0,1]])
    U=N*gi*N.T
    di=[-N*gi*t*gi*N.T for t in units]
    A=s.zeros(10);Y=s.zeros(10)
    verts=list(map(lambda m:s.Matrix(bits(m)),paths(range(4))))
    for t,(i,j) in enumerate(pairs):
        p,b,c=[verts[k] for k in corners if k not in (i,j)]
        C=s.Matrix.hstack(b-p,c-p)
        H=C.T*g*C
        aa,bb,cc=U[i,i],U[j,j],U[i,j]
        assert s.cancel(H.det()-g.det()*(aa*bb-cc**2))==0
        P=C*H.inv()*C.T
        for k,((u,v),du) in enumerate(zip(modes,di)):
            A[t,k]=(1+(u!=v))*P[u,v]
            Y[t,k]=du[i,j]-cc*(du[i,i]/aa+du[j,j]/bb)/2
    R=invlen()
    # Hessian of sum(area*deficit) / sqrt(det g) from -sum dArea*dAngle
    K=-R.T*A.T*Y*R/4
    if K.free_symbols:K=K.applyfunc(s.factor)
    assert K==K.T
    return K
def assemble(K):
    kk=K if isinstance(K,list) else [K]*24
    den=reduce(s.ilcm,[x.q for kh in kk for x in kh],1)
    D=defaultdict(int)
    for p,kh in zip(orders,kk):
        M=np.array(kh*den,dtype=object)
        v=paths(p)
        legs=[(v[a]^v[b],np.array(bits(v[b]))) for a,b in pairs]
        for i,(u,x) in enumerate(legs):
            for j,(w,y) in enumerate(legs):
                if M[i,j]:D[u,w,tuple(y-x)]+=int(M[i,j])
    D={k:v for k,v in D.items() if v}
    assert all(D[w,u,tuple(-x for x in z)]==c for (u,w,z),c in D.items())
    return D,int(den)
def checks(D):
    # A vertex displacement changes the squared length of edge d by
    # 2*d.(xi(head)-xi(tail)). Polynomial annihilation for every wavelength.
    null=defaultdict(int)
    mom0=np.zeros((15,15),dtype=object);mom1=np.zeros((4,15,15),dtype=object)
    mom2=np.zeros((10,15,15),dtype=object)
    for (u,w,z),c in D.items():
        b=bits(w)
        for i,t in enumerate(b):
            if t:
                null[u,i,z]+=c;null[u,i,tuple(int(a)-b1 for a,b1 in zip(z,b))]-=c
        i,j=u-1,w-1
        mom0[i,j]+=c
        for a,t in enumerate(z):mom1[a,i,j]+=c*int(t)
        for l,(a,b) in enumerate(modes):mom2[l,i,j]-=c*int(z[a])*int(z[b])*(1+(a!=b))
    assert not any(null.values())
    X=np.array([dyad(i) for i in range(1,16)],dtype=object)
    assert not np.any(mom0@X)
    # edge locations at midpoints. In this convention there is no odd term
    # even before restriction to the ten components
    for i in range(15):
        for j in range(15):
            for a in axes:
                assert 2*mom1[a,i,j]==(bits(j+1)[a]-bits(i+1)[a])*mom0[i,j]
    # The leading metric pullback also needs first-order midpoint phases.
    correction=np.zeros_like(mom2)
    for l,(a,b) in enumerate(modes):
        for i in range(15):
            for j in range(15):
                correction[l,i,j]=(bits(j+1)[a]-bits(i+1)[a])*(bits(j+1)[b]-bits(i+1)[b])*(1+(a!=b))*mom0[i,j]
    # 8 times coefficient of q_a*q_b in exp(i q.z) shifted to midpoints
    return X.T@(4*mom2+correction)@X,s.Matrix(mom0.tolist()).rank()
def target(r,metric=None):
    g=s.eye(4)+r*s.ones(4) if metric is None else metric
    gi=g.inv()
    # continuum Hessian /sqrt(g) of (1/2) integral R
    def value(q):
        q2=(q.T*gi*q)[0]
        R=[]
        for h in units:
            v=h*gi*q;tr=s.trace(gi*h)
            ric=(q*v.T+v*q.T-h*q2-tr*q*q.T)/2
            G=gi*(ric-g*s.trace(gi*ric)/2)*gi
            R.append([G[i,j]*(1+int(i!=j))/2 for i,j in modes])
        return np.array(R,dtype=object)
    U=[s.eye(4)[:,i] for i in axes]
    Y=[value(x) for x in U]
    return np.array(Y+[value(U[i]+U[j])-Y[i]-Y[j] for i,j in modes[4:]],dtype=object)
def lift():
    # signed difference D_i=1-z_i for backward shifts z_i
    b=s.symbols('b0:4')
    w=s.Matrix(b)
    for m in range(1,16):
        d=s.Matrix(bits(m))
        I=[j for j in axes if d[j]]
        R=d*d.T
        for n in range(2,len(I)+1):
            f=(-1)**(n+1)*sum(s.prod(b[i] for i in comb) for comb in combinations(I,n))
            grad=s.Matrix([f.diff(x) for x in b])
            R+=(d*grad.T+grad*d.T)/n-d.dot(w)*s.hessian(f,b)/(n*(n-1))
        assert R==R.T
        f=1-s.prod(1-b[i] for i in I)
        assert (R*w-d*f).applyfunc(s.expand)==s.zeros(4,1)
        assert R.subs({x:0 for x in b})==d*d.T
        if len(I)==2:
            i,j=I
            assert R[i,j]==1 and R[i,i]==1-b[j] and R[j,j]==1-b[i]
    print('lift: all 15 direction polynomials pass',flush=True)
def main():
    lift()
    for r in [s.Rational(-1,6),s.Integer(0),s.Rational(1,10),s.Rational(1,5),s.Rational(1,4),s.Rational(1,3),s.Integer(1)]:
        K=hessian(r)
        D,den=assemble(K)
        Z,rank=checks(D)
        err=Z-8*den*target(r)
        print('r',r,'nonzero stencil terms',len(D),'den',den,'optical rank',rank,'residual count',np.count_nonzero(err),flush=True)
        if np.any(err):
            print('first',[(u,err[u],Z[u]) for u in zip(*np.nonzero(err))][:4])
        assert not np.any(err)
    print('All exact checks passed.')
if __name__=='__main__':main()
