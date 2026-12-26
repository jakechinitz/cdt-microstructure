"""Two independent tests of local size and shape constraints.
python -B joint_size.py. No changes to archived webs. Basis 00,10,01,11.
"""
from size_kernel import flat,saved,beta,edge_data,exact_bends,insert,drop,Q,Counter
from slide_minimum import audit,changed,analyse
import numpy as np
assert __debug__
I=np.eye(4)
X=np.array([[0.,1.],[1.,0.]])
L=[I-np.kron(np.eye(2),X),I-np.kron(X,np.eye(2))]
n=[np.diag(v) for v in ([0.,1.,0.,1.],[0.,0.,1.,1.])]
def bracket(C):
    return np.abs(C[:,None]@C[None,:]-C[None,:]@C[:,None]).max()
def gap(C):
    return np.linalg.svd(np.vstack(C),compute_uv=False)[-1]
def check(w,i,j,gamma=.25):
    print('two marked faces, N, indices, gamma',len(w)//2,i,j,gamma)
    a,r=edge_data(w)
    rims=(r[i],r[j])
    assert rims[0]&rims[1]
    ids=sorted(set.union(*(set(a[e]) for e in rims[0]|rims[1])))
    b0=exact_bends(w)
    B=np.array([float(b0[c])*I for c in ids])
    D=np.zeros_like(B)
    D1=np.zeros_like(B)
    for e in rims[0]|rims[1]:
        slots=[k for k in range(2) if e in rims[k]]
        l=len(a[e])
        A=l*I+4*sum(n[k] for k in slots)
        K=gamma*sum(L[k] for k in slots)
        assert np.linalg.eigvalsh(A-K)[0]>0
        R=np.linalg.inv(A)
        for c in a[e]:
            z=ids.index(c)
            B[z]+=R-I/l
            D[z]+=beta*(np.linalg.inv(A-K)-R)
            D1[z]+=beta*R@K@R
    C=-beta*B-D
    H=-beta*B-D1
    assert np.allclose(C,C.transpose(0,2,1))
    assert np.linalg.eigvalsh(D).min()>-1e-12
    assert bracket(C)<1e-13 and bracket(H)>1e-10
    assert np.allclose(H[:,1,0],beta*gamma/4*np.array([float(drop(a,r[i]).get(c,0)) for c in ids]))
    x=insert(w,w[i])
    y=insert(w,w[j])
    xy=insert(x,w[j])
    N=len(b0)
    b1,b2,b3=map(exact_bends,[x,y,xy])
    for k,b in enumerate((b0,b1,b2,b3)):
        assert np.allclose(B[:,k,k],[float(b[c]) for c in ids])
    new=np.array([np.diag([0.,float(b1[N+c]),0.,float(b3[N+c])]) for c in range(10)]
             +[np.diag([0.,0.,float(b2[N+c]),float(b3[N+10+c])]) for c in range(10)])
    for z in (b1,b2,b3):
        assert sum(z[N:])==sum(b0)-sum(z[:N])+4*((len(z)-N)//10)
    energies,U=np.linalg.eigh(C.sum(axis=0))
    step=(U*np.exp(-1j*energies))@U.T
    err=np.abs(step.conj().T@step-I).max()
    assert err<1e-12
    # A nontrivial newborn constraint supported only on occupied configurations
    # cannot commute with an old constraint having invertible crossing block.
    sv=[]
    for empty,full in [([0,2],[1,3]),([0,1],[2,3])]:
        sv.append(max(np.linalg.svd(h[np.ix_(empty,full)],compute_uv=False)[-1] for h in C))
    assert min(sv)>1e-6
    print('affected old',len(ids),'max abs commutator first order / exact',bracket(H),bracket(C))
    print('max direct 00 -> 11 in C',abs(C[:,3,0]).max(),'min eig D',np.linalg.eigvalsh(D).min(),'unitary error',err)
    print('stacked min singular value affected old',gap(C),'new bare bend included bracket',bracket(np.concatenate([C,-beta*new])))
    print('invertible crossing blocks, smaller singular values',sv)
    print('newborn bends at first placement',Counter(map(str,b1[N:])))
    assert gap(C)>1e-7

def shell():
    f=flat(3)
    p=insert(f,f[0])
    moves=[z for z in audit(p) if z[3]!=analyse(p)[1]]
    B=[exact_bends(changed(p,z)) for z in moves]
    leaves=[set(changed(p,z)) for z in moves]
    assert min(len(a-b) for i,a in enumerate(leaves) for b in leaves[:i])>2
    all64=[exact_bends(p)]+B
    print('persistent negative sites',[(k,str(max(b))) for k,b in enumerate(zip(*all64)) if max(b)<0])
    assert all(max(v[c] for v in all64)==Q(-4,15) for c in (0,27))
    # For each leaf, even allowing arbitrary nonnegative allocations, a scalar
    # multiple of those allocations cannot have signs of both kinds.
    assert {sum(v) for v in B}=={0,2}
    print('18 first openings from flat + pocket, total / minimum / maximum over cells')
    print(Counter(tuple(map(str,(sum(v),min(v),max(v)))) for v in B))
    assert len(B)==18 and all(min(v)<0<max(v) for v in B)
    # Concrete allocation by absolute bend difference across each swap.
    # Basis flat, inserted, then 18 openings. Size weights on persistent cells.
    base=exact_bends(p)
    dim=len(B)+2
    I0=np.eye(dim)
    V=np.array([[0.]*64,list(map(float,base))]+[list(map(float,v)) for v in B]).T
    S=np.zeros((64,dim,dim))
    for k in range(2,dim):
        weights=abs(V[:,k]-V[:,1])
        weights/=weights.sum()
        S+=weights[:,None,None]*np.outer(I0[k]-I0[1],I0[k]-I0[1])
    W=np.maximum(-V[:,1],0)
    W/=W.sum()
    D=W[:,None,None]*np.outer(I0[1]-I0[0],I0[1]-I0[0])
    print('shape t, size h, min abs summed eigenvalue, min singular value of all local rows')
    for t in (.0719,.514,1.4):
        for h in (39.6353/800,39.6353*59/400):
            C=t*S-h*D-beta*V[:,:,None]*I0
            assert gap(C)>1e-8
            print(t,h,min(abs(np.linalg.eigvalsh(C.sum(axis=0)))),gap(C))
    # Find the positive t for an EXACT summed zero. For a leaf of bend X,
    # leaf equation gives psi_leaf/psi_center=t/(t-beta X).
    # 12 have X=0 and 6 have X=2. Schur complement at center:
    # -4 beta - 12 beta t/(t-2 beta) = 0, i.e. t=beta/2.
    t=beta/2
    h=39.6353/800
    C=t*S-h*D-beta*V[:,:,None]*I0
    state=np.r_[1.,1.,[t/(t-beta*float(sum(v))) for v in B]]
    state/=np.linalg.norm(state)
    residual=C@state
    print('exact summed-zero t',t,'summed residual',np.linalg.norm(residual.sum(axis=0)),
          'local residual',np.linalg.norm(residual),'best local residual',gap(C))
    assert np.linalg.norm(residual.sum(axis=0))<1e-12 and gap(C)>1e-8

if __name__=='__main__':
    for key,ends in [('flat54',((0,0),(0,1))),('a5',((108,1),(271,0))),('a8',((55,0),(55,1)))]:
        w=flat(3) if key=='flat54' else saved(key)
        i,j=[next(k for k,e in enumerate(w) if e[:2]==p) for p in ends]
        check(w,i,j)
    shell()
