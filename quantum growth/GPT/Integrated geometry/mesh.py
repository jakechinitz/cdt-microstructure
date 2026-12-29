"""Periodic tetrahedra. Coordinates used for gluing only. Equal dual conductance."""
import numpy as np,itertools
from scipy.spatial import Delaunay
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import cg
from scipy.sparse.csgraph import connected_components,breadth_first_order
from scipy.sparse.csgraph import dijkstra
from hashlib import sha256
cells=np.array(list(itertools.product(range(3),repeat=3)))
classes=cells.sum(1)%3
def points(seed,count):
    a=np.random.default_rng(seed).random((max(count),27,3))
    return ((a+cells[None,:,:])/3)[np.arange(max(count))[:,None]<count]
def tiled(x,halo):
    pos=[];ids=[];sh=[]
    for a in itertools.product([-1,0,1],repeat=3):
        y=x+a
        mask=((y>=-halo)&(y<=1+halo)).all(1)
        pos.append(y[mask]);ids.append(np.flatnonzero(mask));sh.append(np.tile(a,(mask.sum(),1)))
    P=np.vstack(pos);d=Delaunay(P)
    return d,np.concatenate(ids),np.vstack(sh)
def keys(t,o):
    a=np.argsort(t,axis=1)
    i=np.arange(len(t))[:,None]
    t=t[i,a];o=o[i,a]
    return np.ascontiguousarray(np.column_stack((t,(o-o[:,:1]).reshape(len(t),-1))),dtype=np.int32)
def rowview(a):
    return a.view('V'+str(a.strides[0])).ravel()
def base(x,locate=False):
    for halo in [.23,.36,.52,.78,1.]:
        D,n,s=tiled(x,halo)
        eq=D.equations
        centers=-eq[:,:3]/(2*D.paraboloid_scale*eq[:,3:4])
        ok=((centers>=0)&(centers<1)).all(1)
        simp=D.simplices[ok]
        R=np.linalg.norm(centers[ok]-D.points[simp[:,0]],axis=1)
        if max(R)*(2 if locate else 1)<halo-1e-8:
            t=n[simp];o=s[simp]
            assert len(np.unique(rowview(keys(t,o))))==len(t)
            return t,o,D,n,s
    raise ValueError('uncertified periodic triangulation')
def star(x,m):
    t,o,D,n,s=base(x[:m],True)
    if m==len(x):return t,o
    # Locate each point in a translate of an original tetrahedron.
    key=rowview(keys(t,o))
    where={a.tobytes():i for i,a in enumerate(key)}
    add=x[m:]
    loc=D.find_simplex(add);assert np.all(loc>=0)
    simp=D.simplices[loc]
    r=rowview(keys(n[simp],s[simp]))
    ix=np.array([where[q.tobytes()] for q in r])
    delta=o[ix,np.argmin(t[ix],axis=1)]-s[simp[np.arange(len(simp)),np.argmin(n[simp],axis=1)]]
    # Traverse the existing 1->4 splits. Tetrahedron children replace one corner.
    T=np.empty((len(t)+3*len(add),4),int);O=np.empty((len(T),4,3),int)
    T[:len(t)]=t;O[:len(t)]=o
    paths={}
    top=len(t)
    for no,(i,w) in enumerate(zip(ix,delta),m):
        q=x[no]+w
        chain=paths.setdefault(i,[])
        for c in [i]+chain:
            v=x[T[c]]+O[c]
            b=np.linalg.solve((v[1:]-v[0]).T,q-v[0])
            if b.min()>-1e-10 and b.sum()<=1+1e-10:break
        else:raise ValueError("point outside cavity")
        child=[c,top,top+1,top+2]
        T[child]=T[c].copy();O[child]=O[c].copy()
        T[child,np.arange(4)]=no;O[child,np.arange(4)]=w
        chain.extend(child[1:]);top+=3
    return T,O
def dual(x,t,o):
    assert not np.any(np.diff(np.sort(t,axis=1),axis=1)==0)
    assert np.array_equal(np.unique(t),np.arange(len(x)))
    # Geometric certificate for full cover. Delaunay and stellar subdivision preserve the links.
    a=x[t]+o
    assert abs(abs(np.linalg.det(a[:,1:]-a[:,:1])).sum()/6-1)<1e-9
    faces=np.array(list(itertools.combinations(range(4),3)))
    f=t[:,faces].reshape(-1,3);sh=o[:,faces].reshape(-1,3,3)
    r=rowview(keys(f,sh));order=np.argsort(r)
    u,v=order[::2],order[1::2]
    assert np.all(r[u]==r[v]) and not np.any(r[u[1:]]==r[u[:-1]])
    offset=sh[np.arange(len(f)),np.argmin(f,axis=1)]
    w=offset[u]-offset[v]
    i,j=u//4,v//4
    assert np.all(i!=j)
    B=coo_matrix((np.tile([-1.,1.],len(i)),(np.repeat(np.arange(len(i)),2),np.column_stack((i,j)).ravel())),shape=(len(i),len(t))).tocsr()
    L=(B.T@B).tocsr()
    G=(4*eye(len(t))-L).tocsr()
    assert np.all(np.diff(G.indptr)==4) and np.all(G.data==1) and connected_components(G,directed=False)[0]==1
    edges=np.array(list(itertools.combinations(range(4),2)))
    ne=len(np.unique(rowview(keys(t[:,edges].reshape(-1,2),o[:,edges].reshape(-1,2,3)))))
    assert len(x)-ne+len(t)==0
    return G,L,B,w
def measure(x,t,o,seed):
    G,L,B,w=dual(x,t,o)
    # Minimize sum |w + B phi|^2. Right side has zero mean.
    phi=[];res=0.
    for a in w.T:
        b=-B.T@a
        q,info=cg(L,b,rtol=2e-9,atol=1e-12,maxiter=4000)
        assert info==0
        res=max(res,np.linalg.norm(L@q-b)/np.linalg.norm(b))
        phi.append(q)
    dw=w+B@np.array(phi).T
    eig=np.linalg.eigvalsh(dw.T@dw/len(t))
    assert min(eig)>1e-10
    # Unit dual edge lengths, source tetrahedra chosen uniformly.
    starts=np.random.default_rng(seed+701).choice(len(t),48,replace=False)
    dist=dijkstra(G,directed=True,indices=starts,unweighted=True)
    hops=dist.mean()
    # Unweighted shells around the same sources.
    balls=[np.mean((dist<=z).sum(1)) for z in [2,4,8]]
    frac=max(np.bincount(t.ravel()))/len(t)
    lens=1/np.sqrt(eig)
    return [len(x),len(t),hops,np.prod(lens)**(1/3),max(lens)/min(lens),frac,res,*balls,*lens]
def fingerprint(t,o):
    return sha256(np.sort(rowview(keys(t,o))).tobytes()).hexdigest()
def solve(seed,count,core,kind):
    assert min(count)>=core
    x=points(seed,count)
    t,o=base(x)[:2] if kind=='refill' else star(x,27*core)
    return measure(x,t,o,seed)
if __name__=='__main__':
    for mode in ['refill','split']:
        k=np.full(27,12);a=points(632,k)
        forward=k.copy();forward[11]+=1
        b=points(632,forward)
        fn=lambda x:base(x)[:2] if mode=='refill' else star(x,27*10)
        t,o=fn(a);u,v=fn(b)
        dual(a,t,o);dual(b,u,v)
        assert fingerprint(t,o)!=fingerprint(u,v)
        forward[11]-=1
        assert fingerprint(t,o)==fingerprint(*fn(points(632,forward)))
        print(mode,measure(b,u,v,632),flush=True)
