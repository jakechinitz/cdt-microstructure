"""Spatial 3D simplex action with independent squared lengths. No shape projection.
Time kinetic term = piecewise constant affine metric kinetic form per tetrahedron."""
import numpy as np
from itertools import combinations,permutations,product
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from collections import Counter
from pathlib import Path
import csv
here=Path(__file__).resolve().parent
pairs=list(combinations(range(4),2))
N=np.vstack((-np.ones(3),np.eye(3)))
def basis(e):
    s=np.zeros((4,4));i,j=e;s[i,j]=s[j,i]=1
    return (s[0,1:,None]+s[None,0,1:]-s[1:,1:])/2
E=np.stack(list(map(basis,pairs)))
I=np.eye(3)
def gram(q):return (q@E.reshape(6,9)).reshape(-1,3,3)
def build(n=4,kind='copy',width=.25,r=-.25):
    # A Freudenthal grid in an oblique basis. The reference tetrahedron has
    # no right-angle face, unlike the orthogonal cube subdivision.
    g=np.eye(3)+r
    base=[];coords=[]
    for o in product(range(n),repeat=3):
        for p in permutations(range(3)):
            v=np.zeros((4,3),int)
            for j,i in enumerate(p):v[j+1]=v[j];v[j+1,i]+=1
            base.append(np.ravel_multi_index(((v+o)%n).T,(n,)*3))
            coords.append(v)
    parent=base[0];X=coords[0]
    if kind!='old':
        base=base[1:];coords=coords[1:]
        alt=X if kind=='copy' else X.mean(axis=0)-.2*(X-X.mean(axis=0))
        for m in range(1,16):
            bit=np.array([bool(m&(1<<i)) for i in range(4)])
            base.append(np.where(bit,n**3+np.arange(4),parent))
            coords.append(np.where(bit[:,None],alt,X))
    faces={}
    for i,t in enumerate(base):
        for f in combinations(sorted(t),3):faces.setdefault(f,[]).append(i)
    adj=[set() for t in base]
    for a,b in faces.values():adj[a].add(b);adj[b].add(a)
    assert all(len(a)==4 for a in adj)
    color={0:0};todo=[0]
    while todo:
        a=todo.pop()
        for b in adj[a]:
            if b not in color:color[b]=1-color[a];todo.append(b)
            assert color[b]!=color[a]
    assert len(color)==len(base)
    if kind!='old':assert sum(j<len(base)-15 for a in adj[-15:] for j in a)==4
    t=np.array(base);x=np.array(coords)
    raw=np.sort(t[:,pairs],axis=2).reshape(-1,2)
    edges,ind=np.unique(raw,axis=0,return_inverse=True)
    ids=ind.reshape(-1,6)
    vec=x[:,np.array(pairs)[:,0]]-x[:,np.array(pairs)[:,1]]
    val=np.einsum('...i,ij,...j->...',vec,g,vec)*width**2
    q=np.zeros(len(edges));q[ids]=val
    assert np.max(abs(q[ids]-val))<1.e-13
    return t,edges,ids,q
class Mesh:
    def __init__(self,n,kind,width,r=-.25):
        self.t,self.edges,self.ids,self.q=build(n,kind,width,r)
        self.orig=n**3; self.kind=kind
        self.rows=np.repeat(self.ids,6,axis=1).ravel()
        self.cols=np.tile(self.ids,(1,6)).ravel()
        self.cache=None
    def compute(self,q,p,measure=False):
        ids=self.ids
        g=gram(q[ids]);G=np.linalg.inv(g)
        det=np.linalg.det(g)
        if min(det)<=0 or min(q)<=0:raise ValueError('nonpositive volume or edge')
        V=np.sqrt(det)/6
        U=N@G@N.T
        a=np.array([list(set(range(4))-set(e)) for e in pairs])
        i,j=a.T
        c=-U[:,i,j]/np.sqrt(U[:,i,i]*U[:,j,j])
        if np.max(abs(c))>=1:raise ValueError('degenerate angle')
        d=2*np.pi-np.bincount(ids.ravel(),np.arccos(c).ravel())
        B=G@gram(p[ids]);tr=np.trace(B,axis1=1,axis2=2)
        B2=B@B;tr2=np.trace(B2,axis1=1,axis2=2)
        if measure:
            S=d*np.sqrt(q)
            K=V*(tr2-tr**2)/8
            # Vertex lapse diagnostic, distributing tetrahedron bulk by quarters and edge by halves
            bulk=np.bincount(self.t.ravel(),np.repeat(V,4))/4
            R=np.bincount(self.edges.ravel(),np.repeat(S,2))/2
            energy=np.bincount(self.t.ravel(),np.repeat(K+3*V,4))/4-R
            H=tr/6
            return dict(volume=V.sum(),minV=V.min(),patch=V[-15:].sum() if self.kind!='old' else V[0],S=S.sum(),
                        maxDef=max(abs(d)),Hmin=min(H),Hmax=max(H),Hmean=V@H/V.sum(),
                        vacuumError=max(abs(energy/bulk)),energy=energy.sum(),Rrms=np.sqrt(np.sum(R*R/bulk)/V.sum()),minGram=np.linalg.eigvalsh(g).min())
        F=(B2-tr[:,None,None]*B/2+((tr*tr-3*tr2)/4-6)[:,None,None]*I)@G
        force=(F.reshape(-1,9)@E.reshape(6,9).T)*(V[:,None]/4)
        force=np.bincount(ids.ravel(),force.ravel())+d/(2*np.sqrt(q))
        D=G[:,None,:,:]@E
        Y=np.trace(D,axis1=-2,axis2=-1)
        M=(D.reshape(-1,6,9)@D.transpose(0,1,3,2).reshape(-1,6,9).transpose(0,2,1)-Y[:,:,None]*Y[:,None,:])*V[:,None,None]/4
        A=coo_matrix((M.ravel(),(self.rows,self.cols))).tocsc()
        solver=splu(A)
        acc=solver.solve(force)
        err=max(abs(A@acc-force))
        self.cache=(err,max(abs(acc/q)),min(abs(solver.U.diagonal()))/max(abs(solver.U.diagonal())))
        return acc
if __name__=='__main__':
    for kind in ('old','split','copy'):
        m=Mesh(4,kind,.25);q=m.q
        print(kind,len(q),m.compute(q,2*q,True))
        a=m.compute(q,2*q)
        print('error vs vacuum',max(abs(a/q-4)),m.cache)
