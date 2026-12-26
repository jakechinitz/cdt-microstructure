"""Duhamel error bounds for arbitrary self-adjoint exterior with the saved boundary links.
Use an analytic second-order vanishing leakage estimate and a sharper cubic estimate.
"""
from join_time import *
def run():
    rows,ns,a,cnt=build()
    n=174
    for h,b in [(1,26893),(1,0),(5,26893),(5,0),(-1,26893)]:
        rr=list(make(rows,'all',h,b))
        assert [i for i,r in rr]==list(range(n))
        R=sparse.diags(1/np.sqrt(a[:n]))@mat(rr,len(ns),a)
        H=R[:,:n].toarray();L=R[:,n:].T.tocsr()
        assert np.max(abs(H-H.T))<1e-10 and L[:,:20].nnz==0
        # Keeping boundary self-terms is essential for comparison to any completion
        mu=H[0,0]
        A=H-np.eye(n)*mu
        norm_L=np.sqrt(linalg.eigvalsh((L.T@L).toarray())[-1])
        w=A[:,0];q=A@w
        assert abs(w[1]**2-40*(h/5)**2)<1e-10
        assert np.linalg.norm(L@q)>0 and np.linalg.norm(L@w)==0
        # for all real t, ||L exp(-iAt)e0|| <= a2 t^2 or b2 t^2+b3 t^3
        a2=norm_L*np.linalg.norm(q)/2
        b2=np.linalg.norm(L@q)/2;b3=norm_L*np.linalg.norm(A@q)/6
        print('h beta',h/5,b/1e5,'L norm',norm_L,'a2 b2 b3',a2,b2,b3)
        e,u=linalg.eigh(A)
        for t in [.01,.025,.05,.1,.2,.3,.5]:
            psi=u@(u[0,:]*np.exp(-1j*t*e))
            p=abs(psi)**2
            assert np.isclose(sum(p),1)
            r=min(a2*t**3/3,b2*t**3/3+b3*t**4/4)
            # two-sided integral over triangle x+y<=t
            d=min(a2*a2*t**6/180,b2*b2*t**6/180+2*b2*b3*t**7/420+b3*b3*t**8/1120)
            lo=1-min(1,abs(psi[0])+d)**2
            hi=1-max(0,abs(psi[0])-d)**2
            l30=max(0,np.linalg.norm(psi[20:])-r)**2
            print('t',t,'left seed',lo,hi,'30 lower',l30,'error norm',r)
if __name__=='__main__':run()
