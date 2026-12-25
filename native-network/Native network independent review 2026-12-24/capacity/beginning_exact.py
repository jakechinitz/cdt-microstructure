"""Exact compatibility of the saved graph under proj.py conventions."""
from beginning_audit import *
import sympy as sp
def reduced(incidence=False):
    p,lab=matrices(incidence)
    scale=[2,27720,18,6]  # union sizes 6 to 12
    X=p.transpose(1,0,2)*np.array(scale)[None,:,None]
    assert np.max(abs(X-X.round()))<1e-8
    X,sel=np.unique(X.round().astype(int),axis=0,return_index=True)
    owners=[ix[y] for y in lab[sel] if y!=start]
    # isolate the single row from the 10-cell parent
    X=X[X[:,0,0]==0]
    H=sp.Matrix(X[:,2,20:])
    K=H.T.to_DM().nullspace().to_Matrix()
    print('middle rows, top rank, remaining tests',H.rows,H.rows-K.rows,K.rows)
    assert K*H==sp.zeros(K.rows,H.cols)
    Y=sp.zeros(len(owners),20)
    V=[len(point(web(g))[1]) for g in M.values()]
    for i,j in enumerate(owners):
        assert X[i,2,j]>0
        Y[i,j]=1
    C=K*Y
    b,t,u,d=[K*sp.Matrix(X[:,i,:20])/s for i,s in enumerate(scale)]
    return b,t,u,d,C*sp.diag(0,*[sp.Rational(1,v) for v in V]),(C+b)/20
def common(A,B):
    # All maximal minors of A+xB must vanish for rank loss.
    # A gcd of selected minors bounds the possible values of x.
    x=sp.Symbol('x')
    g=sp.Poly(0,x,domain='QQ')
    rng=np.random.default_rng(712)
    for _ in range(6):
        order=list(map(int,rng.permutation(A.rows)))
        j=(A+B)[order,:].T.to_DM().rref()[1]
        idx=[order[i] for i in j]
        assert len(idx)==A.cols
        F=A[idx,:];G=B[idx,:]
        DM=(F+x*G).to_DM()
        P=sp.Poly(DM.domain.to_sympy(DM.det()),x,domain='QQ')
        g=g.gcd(P)
        print('minor degree',P.degree(),'gcd degree',g.degree())
        if g.degree()<=1:break
    print('necessary factor',sp.factor(g.as_expr()))
    for v in sp.roots(g.as_expr(),x):
        Z=(A+v*B).to_DM().nullspace().to_Matrix()
        print('root',v,'nullity',Z.rows,'modes',Z.tolist())
    return g
def solve():
    b,t,u,d,by_point,by_corner=reduced()
    print('ranks',*[a.to_DM().rank() for a in [b,t,u,d]])
    a=sp.Rational(26893,100000); tau=sp.Rational(514,1000)
    assert u.is_zero_matrix and d.is_zero_matrix
    m=a*b+tau*t
    assert m[:,0].is_zero_matrix and m[:,1:].to_DM().rank()==19
    assert t[:,1:]*sp.ones(19,1)==sp.zeros(t.rows,1)
    print('rule, surviving start only if M=2.6893+20h')
    print('variable bend/swap ratio')
    common(t[:,1:],b[:,1:])
    for label,G in [('per point',by_point),('per corner',by_corner)]:
        print('variable total contents',label)
        common(m[:,1:],G[:,1:])
    print('alternative incidence weighting')
    b,t,u,d,by_point,by_corner=reduced(True)
    print('ranks',*[z.to_DM().rank() for z in (b,t,u,d,by_corner)])
    assert u.is_zero_matrix and d.is_zero_matrix
    m=a*b+tau*t
    print('middle rank',m[:,1:].to_DM().rank(),'modes',m[:,1:].to_DM().nullspace().to_Matrix().tolist())
if __name__=='__main__':solve()
