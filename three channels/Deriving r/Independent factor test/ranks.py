"""Integer minor witnesses for spin-3 patch maps. No production inputs.
Polynomial spinor basis (01 23)^k (02 13)^(6-k), parentheses are determinants.
A nonzero minor in the prime field certifies a nonzero rational minor.
"""
import itertools as it, json, math
from pathlib import Path
import numpy as np
P=1000003
assert all(P%i for i in range(2,math.isqrt(P)+1))
def inverse(x):return pow(int(x)%P,-1,P)
def reduce(A):
    a=A.copy()%P
    n=0;piv=[]
    for i in range(a.shape[1]):
        cand=np.flatnonzero(a[n:,i])
        if not len(cand):continue
        k=n+cand[0];a[[k,n]]=a[[n,k]]
        row=a[n]*inverse(a[n,i])%P
        a=(a-a[:,i,None]*row)%P
        a[n]=row;piv.append(i);n+=1
        if n==len(a):break
    return a,piv
def rank(A):return len(reduce(A)[1])
def inv(A):
    n=len(A);B=reduce(np.hstack((A,np.eye(n,dtype=np.int64))))[0][:,n:]
    assert np.array_equal(A@B%P,np.eye(n))
    return B
def powers(a):
    v=[np.ones_like(a)]
    for k in range(6):v.append(v[-1]*a%P)
    return np.stack(v,-1)
nodes=np.arange(7,dtype=np.int64);V=powers(nodes);L=inv(V)
metric=np.diag([inverse(math.comb(6,k)) for k in range(7)])
E=L.T@(metric@np.fliplr(np.diag([(-1)**i for i in range(7)])))%P@L%P
def det(x,y):return (x[...,0]*y[...,1]-x[...,1]*y[...,0])%P
def basis(n,ext,colors):
    args=[np.stack([np.ones(7,dtype=np.int64),nodes],-1).reshape((1,)*i+(7,)+(1,)*(n-i-1)+(2,)) for i in range(n)]
    args+=[colors[i] for i in ext]
    a,b,c,d=args
    A=det(a,b)*det(c,d)%P;B=det(a,c)*det(b,d)%P
    return powers(A)*powers(B)[...,::-1]%P
def gram():
    # Integral of the real monomial coefficients in the spin inner product.
    b=basis(4,(),None)
    K=L.T@metric%P@L%P
    c=b
    for axis in range(4):
        c=np.moveaxis(np.tensordot(K,c,axes=(1,axis)),0,axis)%P
    G=b.reshape(-1,7).T@c.reshape(-1,7)%P
    assert np.array_equal(G,G.T)
    return G
G=gram();Gi=inv(G)
def columns(n,v,pairs=(),seed=18371):
    rng=np.random.default_rng(seed)
    c=rng.integers(0,P,(v,n,7),dtype=np.int64)
    for pair in pairs:
        # In the coherent polynomial basis aligned maximal fusion multiplies
        # the polynomials, hence its adjoint maps the evaluation vector to a square.
        w=powers(rng.integers(0,P,n,dtype=np.int64))@Gi%P
        for i in pair:c[i]=w
    return c
def leaf(d,b,c):return (c@b.reshape(-1,7).T%P).reshape((len(c),)+(7,)*d)
def arm_case(t,r,bad=False):
    arms=[(1,2,3)]*3 if t==3 else [tuple(j for j in range(4) if j!=i) for i in range(4)]
    if bad:arms=[(i,)*3 for i in range(1,4)]
    base=(0,) if t==3 else ()
    if r==3:return base,arms,None
    outer=arms[:];inside=[]
    for i,q in enumerate(arms):
        f=i+1 if t==3 else (i+1)%4
        if t==4: outer[i]=(i,f,(i+2)%4)
        inside.append(tuple(k for k in q if k!=f))
    return base,inside,outer
def star(t,r,C,bad=False):
    base,arms,outer=arm_case(t,r,bad)
    check=list(base)+list(it.chain.from_iterable(arms+(outer or [])))
    assert [check.count(i) for i in range(4)]==([1,r,r,r] if t==3 else [r]*4)
    a=[];core=leaf(t,basis(t,base,np.array([[0,1]],dtype=np.int64)),C[0])
    for x in range(2,(7 if t==3 else 6*r+1)+2):
        colors=np.array([[0,1],[1,0],[1,1],[1,x]],np.int64)
        Y=core
        for j,e in enumerate(arms):
            u=leaf(1+(outer is not None),basis(1+(outer is not None),e,colors),C[1+j])
            if outer is not None:
                v=leaf(1,basis(1,outer[j],colors),C[1+t+j])@E%P
                u=(u@v[...,None])[:,:,0]%P
            m=u@E%P
            Y=(m[:,None,:]@Y.reshape(len(m),7,-1))[:,0]%P
        a.append(Y[:,0])
    return np.array(a)
def cycle(t,r,pairs=True):
    if (t,r)==(4,3):ext=[(0,1),(0,2),(1,2),(1,3),(2,3),(0,3)]
    if (t,r)==(4,5):ext=[(0,1),(1,2),(2,3),(3,0)]*2+[(0,2),(1,3)]
    if (t,r)==(3,5):ext=[(0,1),(2,3),(1,2),(1,3),(2,3),(1,2),(2,3),(1,3)]
    q=list(it.chain.from_iterable(ext));n=len(ext)
    assert [q.count(i) for i in range(4)]==([1,r,r,r] if t==3 else [r]*4)
    C=columns(48,n,[(k,k+1) for k in range(0,n,2)] if pairs else ())
    a=[]
    for x in range(2,(7 if t==3 else 6*r+1)+2):
        colors=np.array([[0,1],[1,0],[1,1],[1,x]],np.int64)
        for i,e in enumerate(ext):
            b=leaf(2,basis(2,e,colors),C[i])@E%P
            y=b if i==0 else y@b%P
        a.append(np.trace(y,axis1=1,axis2=2)%P)
    return dict(faces=ext,rank=rank(np.array(a)))
def chain(paper=True):
    C=columns(22,4,[(0,1),(2,3)])
    a=[]
    for x in range(2,9):
        cols=np.array([[0,1],[1,0],[1,1],[1,x]],np.int64)
        def perm(B,n,ix):
            # Restore each node's port order as printed in Q.11b.
            # Re-evaluate with the axes carried along in their original order.
            args=[np.stack([np.ones(7,dtype=np.int64),nodes],-1).reshape((1,)*i+(7,)+(1,)*(n-i-1)+(2,)) for i in range(n)]
            args+=[cols[k] for k in B]
            a,b,c,d=[args[j] for j in (ix if paper else range(4))]
            A=det(a,b)*det(c,d)%P;Y=det(a,c)*det(b,d)%P
            return powers(A)*powers(Y)[...,::-1]%P
        u=leaf(1,perm((0,1,2),1,[1,2,3,0]),C[0])@E%P
        for k,e in [(1,(1,2)),(2,(1,3))]:
            u=(u[:,None,:]@leaf(2,perm(e,2,[0,2,3,1]),C[k]))[:,0,:]%P@E%P
        a.append((u*leaf(1,basis(1,(2,3,3),cols),C[3])).sum(1)%P)
    return rank(np.array(a))
def test():
    result={'prime':P,'paper_chain_paired':chain(),'alternative_port_order':chain(False)}
    assert result['paper_chain_paired']==7
    for t in (3,4):
        C=columns(72,1+2*t)
        old=star(t,3,C);new=star(t,5,C)
        # Hold all new cell inputs fixed. A factorization via the old
        # code requires every new output row to be in the old row span.
        C[t+1:]=C[t+1:,:1]
        fixed=star(t,5,C)
        Y=np.vstack([old,fixed])
        r=dict(old=rank(old),larger=rank(new),larger_fixed=rank(fixed),stacked=rank(Y))
        if t==3:
            r['own_face']=rank(star(3,3,C,True))
            r['old_center_pair']=rank(star(3,3,columns(22,4,[(0,1)])))
            r['old_disjoint_algebraic']=rank(star(3,3,columns(22,4,[(0,1),(2,3)])))
        else:
            r['paper_cycle_paired']=cycle(4,3)
            r['old_center_pair']=rank(star(4,3,columns(36,5,[(0,1)])))
        r['larger_cycle_paired']=cycle(t,5)
        result[str(t)]=r
    return result
if __name__=='__main__':print(json.dumps(test(),indent=2))
