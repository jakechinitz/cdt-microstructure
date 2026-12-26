"""Directional Euler-Lagrange checks from the scalar action, with no use of
the analytic acceleration or assembled mass for computing the momenta."""
from ball_run import *
def scalar(m,q,p):
    g=gram(q[m.ids]);G=np.linalg.inv(g);B=G@gram(p[m.ids])
    V=np.sqrt(np.linalg.det(g))/6
    U=N@G@N.T
    a=2*np.pi*np.sqrt(q).sum()
    for i,j in pairs:
        f=tuple(k for k in range(4) if k not in (i,j))
        a-=np.sqrt(q[m.ids[:,pairs.index(f)]])@np.arccos(-U[:,i,j]/np.sqrt(U[:,i,i]*U[:,j,j]))
    return a+V@((np.trace(B@B,axis1=1,axis2=2)-np.trace(B,axis1=1,axis2=2)**2)/8-3)
def mom(m,q,p,v):
    # L quadratic in p
    return (scalar(m,q,p+v)-scalar(m,q,p-v))/2
if __name__=='__main__':
    rng=np.random.default_rng(318)
    for kind,mode in [('old','inherited'),('split','inherited'),('copy','slow')]:
        m=Mesh(4,kind,.25);p,x=launch(m,mode)
        q=m.q.copy();p=p+q*rng.normal(size=len(q))
        acc=m.compute(q,p)
        vals=[]
        for i in range(4):
            v=q*rng.normal(size=len(q))
            def test(t):
                d=(mom(m,q+t*p,p+t*acc,v)-mom(m,q-t*p,p-t*acc,v))/(2*t)
                grad=(scalar(m,q+t*v,p)-scalar(m,q-t*v,p))/(2*t)
                return d-grad
            vals.append(abs((4*test(.000005)-test(.00001))/3))
        print(kind,'max absolute directional residual',max(vals))
        assert max(vals)<1.e-5
    for h in [.5,.25,.125,.0625]:
        m=Mesh(4,'copy',h)
        z=m.compute(m.q,m.q*2,True)
        print('h, max lapse error, spatial S, max angle',h,z['vacuumError'],z['S'],z['maxDef'])
