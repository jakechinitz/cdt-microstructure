"""Direct angle differences using projected apex rays. Preserve unfiltered debug data."""
from angles import *
def direct(s,F):
    # Dot products of the four rays from hinge vertex zero.
    def g(i,j):
        return (s[:,0,i]+s[:,0,j]-s[:,i,j])/2
    a=g(1,1);c=g(2,2);b=g(1,2);det=a*c-b*b
    def proj(i,j):
        return g(i,j)-((c*g(i,1)-b*g(i,2))*g(j,1)+(a*g(i,2)-b*g(i,1))*g(j,2))/det
    return 2*np.pi-F@np.arccos(proj(3,4)/np.sqrt(proj(3,3)*proj(4,4)))
def check(r):
    x,F,A=build(r)
    J,apply,flat,err=op(x,F)
    unit_scalar=np.zeros(20);unit_scalar[[5,11]]=np.sqrt(3)
    P=A*(J@unit_scalar)[:,None]
    def rank(p):return int((la.svdvals(p)>1e-9).sum())
    # Projected rank from difference of absolute ranks, before any inversion
    ranks=[(rank(p),rank(p[:,:15])) for p in (A,P,J)]
    assert ranks[1][0]==ranks[1][1] and ranks[2][0]-ranks[2][1]==5
    read=np.linalg.pinv(J,rcond=1e-10)[15:]
    dx=x[:,:,None,:]-x[:,None,:,:]
    s=(dx*dx).sum(-1)
    zero=abs(direct(s,F)).max()
    assert zero<1e-8
    test=[]
    for i,rot in enumerate((np.eye(3),np.linalg.qr(np.random.default_rng(151).normal(size=(3,3)))[0])):
        assert np.linalg.det(rot)>0
        u=np.r_[1.,-rot[:,2]]
        for k in (.4,.2,.1,.05):
            a=x@u
            # Exact first variation from the antiderivative of the plane perturbation.
            aa,bb=k*a[:,:,None],k*a[:,None,:]
            fac=np.divide(np.sin(aa)-np.sin(bb),aa-bb,out=np.cos((aa+bb)/2),where=abs(aa-bb)>1e-9)
            errors=[];delta=[]
            for q in (Q[0],Q[2],None):
                h=np.eye(4) if q is None else la.block_diag(0.,rot@q@rot.T)
                ds=fac*((dx@h)*dx).sum(-1)
                eps=1e-5
                m=(direct(s+eps*ds,F)-direct(s-eps*ds,F))/(2*eps)
                got=((read@m)@Q.reshape(5,-1)).reshape(3,3)*2/k**2
                expected=np.zeros((3,3)) if q is None else rot@q@Jspin@rot.T
                errors.append(float(la.norm(got-expected)))
                delta.append(float(la.norm(read@(m-apply(ds)))*2/k**2))
            test.append(dict(direction=i,k=k,errors=errors,worst=max(errors),derivative_mismatch=max(delta)))
    return dict(r=r,ranks=ranks,zero=zero,tests=test)
Jspin=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,0.]])
if __name__=='__main__':
    job=guard.limit()
    out=[check(r) for r in (-.1,-.2)]
    for x in out:print(x['r'],x['ranks'],x['zero'],[y['worst'] for y in x['tests']],max(y['derivative_mismatch'] for y in x['tests']))
    put(here/'check_angles.json',out)
