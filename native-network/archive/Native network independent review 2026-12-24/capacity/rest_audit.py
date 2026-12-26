"""Independent spatial audit. Decode the producer's edge and cell ordering.
Reconstruct angle sums from inverse Gram matrices. No archive extraction."""
from pathlib import Path
from itertools import combinations
from collections import Counter,defaultdict
from types import SimpleNamespace
from io import BytesIO
import tarfile
import numpy as np
import scipy.sparse as sp
assert __debug__
here=Path(__file__).resolve().parent
archive=here.parents[1]/'Native network toy 2026-12-23/growth by contents/empty pocket at rest/shapes_and_logs.tgz'
def saved(name):
    with tarfile.open(archive) as f:return np.load(BytesIO(f.extractfile(name+'.npy').read()),allow_pickle=False)
V0=8/np.sqrt(27.)
AF=np.sqrt(6.)
ij=np.array(list(combinations(range(4),2)))
def decode(post=True):
    z=np.load(here/'certified_birth.npz')
    # Match the emitted tetrahedron order from the archive's DFS protocol.
    facets=Counter()
    B=np.sort(z['simplices'],axis=1)
    for i in range(5):facets.update(map(tuple,np.delete(B,i,axis=1)))
    adj=defaultdict(list)
    L=[f for f,k in facets.items() if k==1 and (min(f)>=2000)==post]
    for f in L:
        for h in combinations(f,3):adj[h].append(f)
    queue=[L[0]];seen=set(queue);T=[]
    while queue:
        f=queue.pop()
        # Incoming cells have indices 1400..1453. New cells have 2040..2049.
        a=[v for v in f if 2040<=v<2050 or 2400<=v<2454 or 1400<=v<1454]
        b=[v for v in f if 2020<=v<2040 or v>=2900 or 2200<=v<2308 or 1200<=v<1308 or v==1020]
        assert len(a)==len(b)==1
        T.append(a+b+[v for v in f if v not in a+b])
        for h in combinations(f,3):
            for nxt in adj[h]:
                if nxt not in seen:seen.add(nxt);queue.append(nxt)
    assert len(seen)==len(L)
    names,t=np.unique(T,return_inverse=True)
    t=t.reshape(-1,4)
    centers,cell=np.unique(t[:,0],return_inverse=True)
    faces,face=np.unique(t[:,1],return_inverse=True)
    verts=np.unique(t[:,2:])
    nv=len(names);nc=len(centers);nf=len(faces)
    assert (nv,nc,nf,len(t))==((260,64,128,1536) if post else (216,54,108,1296))
    d={}
    te=np.array([[d.setdefault(tuple(sorted((v[i],v[j]))),len(d)) for i,j in ij] for v in t])
    E=np.array(list(d));ne=len(E)
    ty=np.where(np.isin(E,centers).any(1),0,np.where(np.isin(E,faces).any(1),1,2))
    slots=[sorted(set(t[cell==k].ravel())-{c})+[c] for k,c in enumerate(centers)]
    assert all(len(q)==15 for q in slots)
    G=np.array([[slots[k].index(v)+k*15 for v in row] for row,k in zip(t,cell)])
    # regular cage, d=1
    q0=np.ones(ne);q0[te[:,0]]=.25;q0[te[:,3:5]]=11/12
    m=Counter(zip(cell,t[:,2]));m.update(zip(cell,t[:,3]))
    for i in (2,3):
        for k,v,e in zip(cell,t[:,i],te[:,i-1]):q0[e]=1 if m[k,v]==6 else 4/3
    return SimpleNamespace(**locals())
def toq(w,X):
    P=X.reshape(-1,3)[w.G]
    q=((P[:,ij[:,0]]-P[:,ij[:,1]])**2).sum(axis=2)
    length=np.bincount(w.te.ravel(),q.ravel())/np.bincount(w.te.ravel())
    return length,np.max(abs(q/length[w.te]-1))
def metrics(w,q):
    a,b=ij.T
    L=np.zeros((len(w.t),4,4))
    L[:,a,b]=L[:,b,a]=q[w.te]
    gram=(L[:,:3,3,None]+L[:,None,3,:3]-L[:,:3,:3])/2
    eig=np.linalg.eigvalsh(gram)
    assert eig.min()>0
    S=np.vstack((np.eye(3),-np.ones(3)))
    H=S@np.linalg.inv(gram)@S.T
    D=np.sqrt(H.diagonal(axis1=1,axis2=2))
    angles=np.arccos(-H[:,a,b]/(D[:,a]*D[:,b]))[:,::-1]
    d=1-np.bincount(w.te.ravel(),angles.ravel())/(2*np.pi)
    R=np.bincount(w.E.ravel(),np.repeat(.5*d*np.sqrt(q),2))
    v=np.bincount(w.cell,np.sqrt(np.linalg.det(gram))/6)/V0
    a1,b1,c1=q[w.te[:,3:]].T
    A=np.bincount(w.face,np.sqrt(4*a1*b1-(c1-a1-b1)**2)/8)/AF
    return SimpleNamespace(**locals())
def gradient(w,z):
    a,b=ij.T
    H=z.H
    pair=lambda i,j:H[:,i[:,None],j[None,:]]
    aa,ab,ba,bb=pair(a,a),pair(a,b),pair(b,a),pair(b,b)
    dH=(aa*bb+ab*ba)/2
    h=H[:,a,b]
    A=z.D[:,a]**2
    B=z.D[:,b]**2
    dt=(dH-h[:,:,None]/2*(aa*ab/A[:,:,None]+ba*bb/B[:,:,None]))/np.sqrt(A*B-h**2)[:,:,None]
    def assemble(v,i,j,shape):
        v,i,j=np.broadcast_arrays(v,i,j)
        return sp.coo_matrix((v.ravel(),(i.ravel(),j.ravel())),shape).tocsr()
    J=assemble(-dt[:,::-1,:]/(2*np.pi),w.te[:,:,None],w.te[:,None,:],(w.ne,w.ne))
    I=assemble(1,w.E,np.arange(w.ne)[:,None],(w.nv,w.ne))
    q=z.q
    JR=I@(sp.diags(np.sqrt(q)/2)@J@sp.diags(q)+sp.diags(np.sqrt(q)*z.d/4))
    e=w.te[:,3:]
    y=q[e]
    area=np.sqrt(4*z.a1*z.b1-(z.c1-z.a1-z.b1)**2)/4
    JA=assemble((y.sum(1)[:,None]-2*y)*y/(32*AF*area[:,None]),w.face[:,None],e,(w.nf,w.ne))
    D=sp.vstack([JR,JA]).toarray()
    v=np.cos(np.arange(len(q)))
    def f(u):
        Y=metrics(w,q*np.exp(u*v))
        return np.r_[Y.R,Y.A]
    h=1e-6
    err=max(abs((8*(f(h)-f(-h))-f(2*h)+f(-2*h))/(12*h)-D@v))
    print('directional max error',err,'max derivative',max(abs(D@v)))
    assert err<5.e-7
    s=np.linalg.svd(D,compute_uv=False)
    print('joint Jacobian',D.shape,'smallest singular',s[-1],'derivative check',err)
    return s[-1]
def audit(w,q,name):
    z=metrics(w,q)
    frozen=np.all(abs(q[w.te]/w.q0[w.te]-1)<1e-10,axis=1)
    count=np.bincount(w.cell,frozen)==24
    print(name,'sum',sum(z.v),'min,max',min(z.v),max(z.v),'10 new',sum(z.v[:10]),'old',sum(z.v[10:]),'unchanged regular cells',sum(count))
    print('min Gram eigenvalue',z.eig.min(),'max area error',max(abs(z.A-1)),'point max,norm',max(abs(z.R)),np.linalg.norm(z.R))
    print('max bend at internal, face, cage edges',*[max(abs(z.d[w.ty==k])) for k in range(3)],'net, absolute, squared',np.sqrt(q)@z.d,np.sqrt(q)@abs(z.d),np.sqrt(q)@z.d**2)
    return z
if __name__=='__main__':
    w=decode()
    for name in ['d_1A_0_0','d_1A_0.02_1','fr_A3_0_0','fr_A2_0_0']:
        o=audit(w,np.exp(saved(name)),name)
        assert gradient(w,o)>1e-6
        assert max(abs(o.R))<1e-10 and max(abs(o.A-1))<1e-10 and min(o.v)>.429 and max(o.v)<1.135
    for name in ['p_9_0.04_1','p_3_0.04_2']:
        q,err=toq(w,saved(name))
        print('matching',err)
        audit(w,q,name)
    audit(w,w.q0,'regular cages')
