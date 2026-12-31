"""Analytic unit tetrahedron tori and exact transport checks. No sampled histories."""
from wind import *
perms=list(itertools.permutations(range(3)))
I=np.eye(3,dtype=int)
def dual():
    # One state per tetrahedron in a periodic fundamental cube.
    # Opposite first/last vertex = enter neighbor cube.
    L=np.zeros((6,6));b=np.zeros((6,3));h=[]
    for i,(a,b0,c) in enumerate(perms):
        for rot,offset in [((b0,c,a),I[a]),((b0,a,c),0*I[a]),((a,c,b0),0*I[c]),((c,a,b0),-I[c])]:
            j=perms.index(rot)
            h.append((i,j,offset))
            L[i,i]+=1;L[i,j]-=1;b[i]+=offset
    f=np.linalg.pinv(L)@b
    assert np.max(abs(L@f-b))<1e-10
    D=np.array([d+f[j]-f[i] for i,j,d in h])
    return D.T@D/len(h)
def mesh(B):
    # Columns are period vectors. Upper triangular with positive diagonal.
    size=np.diag(B)
    assert np.array_equal(np.triu(B),B)
    p=np.indices(tuple(size)).reshape(3,-1).T
    r=np.array([np.vstack([np.zeros(3,dtype=int),I[list(x)].cumsum(0)]) for x in perms])
    X=(p[:,None,None,:]+r).reshape(-1,4,3)
    R=X.copy();U=np.zeros_like(X)
    for k in (2,1,0):
        U[:,:,k]=R[:,:,k]//size[k];R-=U[:,:,k,None]*B[:,k]
    V=np.ravel_multi_index(R.transpose(2,0,1),size)
    a=np.argsort(V,axis=1)
    T=np.take_along_axis(V,a,axis=1)
    W=np.take_along_axis(U,a[:,:,None],axis=1)
    assert len(np.unique(T,axis=0))==len(T) and np.min(np.diff(T,axis=1))>0
    i,j=np.triu_indices(4,1)
    pairs=np.stack([T[:,i],T[:,j]],axis=2).reshape(-1,2)
    E,idx,inv=np.unique(pairs,axis=0,return_index=True,return_inverse=True)
    z=(W[:,j]-W[:,i]).reshape(-1,3)
    assert np.array_equal(z[idx][inv.ravel()],z)
    assert index3(cycles(len(p),E,z[idx]))==1
    return energy(len(p),E,T,z[idx],True)[0]
def fun(x,f):
    l,u=np.linalg.eigh(x);return (u*f(l))@u.T
def logstep(m,q):
    A=fun(shape(m),np.sqrt)
    return fun(A@np.linalg.inv(shape(q))@A,np.log)
def main():
    # Per cube, each of six orderings contributes three unit-axis edges,
    # two double increments and one triple increment.
    D=10*(I+np.ones((3,3)))/(12*np.sqrt(2))
    D2=dual()
    specs={'base':6*I,'scale':7*I,'xx':np.diag([7,6,6]),'yy':np.diag([6,7,6])}
    for i,j in itertools.combinations(range(3),2):
        for k in [-1,1]:
            B=6*I;B[i,j]=k;specs[f'{i}{j}_{k}']=B
    A=[];rows={};Z=[]
    for name,B in specs.items():
        guard.gate()
        M=mesh(B)
        U=np.linalg.inv(B)
        ref=np.linalg.det(B)*U@D@U.T
        R=U@D2@U.T
        if name=='base':M0=M;ref0=ref;R0=R
        y=logstep(M0,M);y0=logstep(ref0,ref);y2=logstep(R0,R)
        norm=np.linalg.norm(y0)
        if norm>1e-10:
            A.append(y.ravel())
            Z.append((np.linalg.norm(y-y0)/norm,np.linalg.norm(y-y2)/norm))
        else:assert np.linalg.norm(y)<1e-9
        rows[name]=dict(period=B,energy=M,expected=ref,relative_tensor=y,reference_tensor=y0,dual_tensor=y2)
        assert np.allclose(M,ref,atol=1.e-9)
    A=np.stack(A);sing=np.linalg.svd(A,compute_uv=False)
    rank=np.linalg.matrix_rank(A,tol=1e-8)
    assert rank==5
    result=dict(rank=rank,singular=sing,continuum=D,dual=D2,max_relative_errors=np.max(Z,axis=0),
         principal_ratios=np.linalg.eigvalsh(shape(M0)),det_over_vol=np.linalg.det(M0)/(6**3/np.sqrt(2)))
    print(result)
    save('standards.json',dict(summary=result,inputs=rows))
if __name__=='__main__':
    job=guard.limit();main()
