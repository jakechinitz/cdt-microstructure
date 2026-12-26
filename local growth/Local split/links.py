"""Spatial three-way split, one parent per A/B pair. No periodic seams cut."""
from pathlib import Path
import sys,os,time,json
from datetime import datetime
os.environ['OMP_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']='1'
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'Adaptive diamond'))
from model import L,G,F,graph
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
def output(tag):
    p=base/datetime.now().strftime(tag+'_%Y%m%d_%H%M%S_%f')
    p.mkdir();print(p.name,flush=True);return p
def save(path,x):
    with path.open('x') as f:json.dump(x,f,indent=1,default=lambda y:y.item())
dirs=np.vstack([np.zeros(3,dtype=int),np.eye(3,dtype=int)])
A=np.indices((3,)*3).reshape(3,-1).T.copy()
B=A.copy()
# Shift two B representatives on each face into the previous triplet.
for i in range(3):
    y,z=np.delete(A,i,axis=1).T
    B[(A[:,i]==2)&(y+z==1),i]=-1
def index(x):return (x%3)@np.array([9,3,1])
def build():
    common=[];cross=[];caps=[]
    for i in range(3):
        plus=[];minus=[]
        for a,v in enumerate(B):
            for k,d in enumerate(dirs):
                shift=(v+d)//3;b=index(v+d)
                if not np.any(shift):
                    if i==0:common.append((a,k,b))
                elif shift[i]==1:plus.append((a,k,b))
                elif shift[i]==-1:minus.append((a,k,b))
        assert len(plus)==7 and len(minus)==6
        # Positive crossing from left group, negative crossing from right group.
        port=next(t for t in plus if t[2]==0)
        plus.remove(port);cross.append((port,plus,minus))
    # Find a fixed cap template valid with any subset of the six neighbours absent.
    from itertools import permutations
    occupied={(a,b) for a,_,b in common}
    opts=[]
    for _,plus,minus in cross:
        for send,recv in [(plus,minus),(minus,plus)]:
            rows=[]
            delta=(np.array([A[u[2]] for u in recv])[None,:,:]-(np.array([B[u[0]] for u in send])[:,None,:]+.25))@F.T
            dd=np.sum(delta**2,axis=2)
            for perm in permutations(range(6)):
                items=[(u[0],u[1],recv[j][2]) for u,j in zip(send,perm)]
                pairs={(a,b) for a,_,b in items}
                if len(pairs)!=6 or pairs&occupied:continue
                dist=dd[range(6),perm]
                rows.append((max(dist),sum(dist**2),items,pairs))
            opts.append(sorted(rows,key=lambda q:q[:2]))
    def pick(i,used):
        if i==6:return []
        for _,_,items,pairs in opts[i]:
            if not used&pairs:
                rest=pick(i+1,used|pairs)
                if rest is not None:return [items]+rest
    sol=pick(0,set())
    assert sol
    return common,cross,list(zip(sol[::2],sol[1::2]))
common,cross,caps=build()
class Mesh:
    def __init__(self,mask):
        n=len(mask);self.n=n
        ids=np.arange(n**3).reshape(mask.shape)
        m=mask.ravel()
        counts=1+26*m.astype(int)
        offset=np.cumsum(counts)-counts
        N=int(sum(counts));self.N=N
        parent=np.repeat(ids.ravel(),counts)
        sub=np.arange(N)-offset[parent]
        self.parent=parent;self.sub=sub;self.fine=m[parent];self.mask=mask.copy()
        self.h=np.where(self.fine,1/3,1.)
        xyz=np.indices(mask.shape).reshape(3,-1).T[parent]
        self.ix=(3*xyz+A[sub])@np.array([(3*n)**2,3*n,1])
        self.anchor=offset
        self.x=xyz+A[sub]/3
        self.y=xyz+np.where(self.fine[:,None],(B[sub]+.25)/3,.25)
        links=np.full((N,4),-1,dtype=int)
        def fill(p,q,items):
            if not len(p):return
            a,k,b=np.asarray(items).T
            links[p[:,None]+a,k]=q[:,None]+b
        fine=offset[m]
        fill(fine,fine,common)
        links[offset[~m],0]=offset[~m]
        for i,(port,plus,minus) in enumerate(cross):
            j=np.roll(ids,-1,i).ravel()
            left=offset;right=offset[j]
            links[left+port[0]*m,port[1]]=right
            both=m&m[j]
            fill(left[both],right[both],plus);fill(right[both],left[both],minus)
            for d,y in enumerate([left[m&~m[j]],right[~m&m[j]]]):fill(y,y,caps[i][d])
        assert links.min()>=0 and links.max()<N
        assert np.all(np.diff(np.sort(links),axis=1)>0)
        assert np.all(np.bincount(links.ravel(),minlength=N)==4)
        self.links=links
        self.rev=np.argsort(links.ravel(),kind='stable').reshape(N,4)
        self.back=self.rev//4
        mat=csr_matrix((np.ones(4*N),links.ravel(),np.arange(0,4*N+1,4)),shape=(N,N))
        # Full bipartite connectivity by the two-hop graph.
        assert connected_components(mat@mat.T,directed=False,return_labels=False)==1
        dif=(self.x[links]-self.y[:,None,:]+n/2)%n-n/2
        self.d2=np.sum((dif@F.T)**2,axis=2)
        self.vol=np.tile(self.h**3,2)
        self.w=np.maximum(self.h[:,None],self.h[links])
    def lap(self,q):
        a,b=np.split(q,2)
        x=((a[self.links]-b[:,None])*self.w)
        return (4*(self.n/L)**2/self.vol)*np.r_[-np.sum(x.ravel()[self.rev],axis=1),x.sum(1)]
    def check(self):
        if np.all(self.mask) or not self.mask.any():
            n=self.n*(3 if self.mask.all() else 1)
            ind=self.ix if self.mask.all() else np.arange(self.N)
            bi=(np.rint(3*self.y-.25).astype(int)%n)@np.array([n*n,n,1]) if self.mask.all() else ind
            assert np.array_equal(ind[self.links],graph(n)[self.N:][bi])
        assert np.max(self.d2)<2.01
        assert abs(self.vol.sum()/(2*self.n**3)-1)<1e-12
        return dict(sites=2*self.N,max_link=np.sqrt(self.d2.max()/.375))
if __name__=='__main__':
    out=output('gates')
    rng=np.random.default_rng(26)
    res=[]
    for n in (5,9):
        a=np.zeros((n,)*3,bool);a[0,0,0]=1
        for m in [a]+[rng.random(a.shape)<u for u in [0,.01,.1,.5,.8,.99,1]]:
            g=Mesh(m);r=g.check()
            x=rng.normal(size=2*g.N);r['flux']=abs(g.vol@g.lap(x))/(np.linalg.norm(g.vol)*np.linalg.norm(g.lap(x)))
            assert r['flux']<1e-12
            res.append(r);print(r)
    save(out/'ok.json',res)
