"""Tetrahedral geometry and proper-time variation. No cosmological target in the update."""
from itertools import combinations, permutations
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

EYE = np.eye(3)
AX = (0, 1, 2)
PAIRS = list(combinations(range(4), 2))
OPP = np.array([sorted(set(range(4))-set(e)) for e in PAIRS]).T
DIRECTIONS = np.array([[m >> i & 1 for i in AX] for m in range(1,8)])
BARY = np.vstack((-np.ones(3), EYE))
trace = lambda a: np.trace(a, axis1=-2, axis2=-1)
ext = lambda a: np.asarray(a)[...,None,None]
sym = lambda a: (a+a.swapaxes(-1,-2))/2


def check_ports(a, polarity):
    count = len(a)
    if (a.shape != (count,4) or a.min()<0 or a.max()>=count or
        np.any(np.diff(np.sort(a,axis=1),axis=1)==0)):
        raise ValueError("bad neighbor")
    for p in range(4):
        if not np.array_equal(a[a[:,p],p],np.arange(count)) or np.any(polarity[a[:,p]]==polarity):
            raise ValueError("bad reverse or polarity")
    graph = csr_matrix((np.ones(4*count,np.int8),a.ravel(),np.arange(0,4*count+1,4)),shape=(count,count))
    if connected_components(graph,directed=False,return_labels=False)!=1:
        raise ValueError("disconnected")


def difference(x, i, adj):
    return x-np.roll(x, -1 if adj else 1, axis=i)


def lift(x, adj=False):
    """Linear squared-edge map, or its transpose. Entries indexed at the head.
    Specialization of PATCH_ANGLES to 3 axes. Symmetric inputs and Frobenius product."""
    out = np.zeros(x.shape[:3]+((3,3) if adj else (7,)),dtype=x.dtype)
    def D(a,i):
        return difference(a,i,adj)
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        si,sj,p = (1<<i)-1,(1<<j)-1,(1<<i)+(1<<j)-1
        def diag(a):
            return a-D(a,j)-D(a,k)+(2/3)*D(D(a,j),k)
        def cross(a):
            b = D(a,k)
            return a-b/2+(D(b,i)+D(b,j)-D(b,k))/6
        if adj:
            a = x[...,p]
            out[...,i,i] += x[...,si]+diag(x[...,6])+a-D(a,j)
            out[...,j,j] += a-D(a,i)
            out[...,i,j] = out[...,j,i] = a+cross(x[...,6])
        else:
            u,v,z = x[...,i,i],x[...,j,j],x[...,i,j]
            out[...,si] = u
            out[...,p] = u-D(u,j)+v-D(v,i)+2*z
            out[...,6] += diag(u)+2*cross(z)
    return out


class Web:
    edge_map = staticmethod(lift)
    def __init__(self,n,length):
        if n<4 or n%4 or length<=0:
            raise ValueError("positive period with a multiple of four sites required")
        self.n,self.dx,self.shape = n,length/n,(n,)*3
        grid = np.arange(n**3,dtype=np.int32).reshape(self.shape)
        cells, edges = [],[]
        for p in permutations(AX):
            masks = np.r_[0,np.cumsum(1<<np.array(p))]
            v = np.stack([np.roll(grid,tuple(-int(i) for i in d),axis=AX).ravel()
                          for d in np.vstack((np.zeros(3,int),DIRECTIONS))[masks]],axis=1)
            cells.append(v)
            edges.append(np.stack([7*v[:,j]+(masks[j]^masks[i])-1 for i,j in PAIRS],axis=1))
        self.cells = np.concatenate(cells)
        self.ids = np.concatenate(edges).astype(np.int32)

    def ports(self):
        colors = np.indices(self.shape).sum(axis=0).ravel()[self.cells]%4
        ordered = np.take_along_axis(self.cells,np.argsort(colors,axis=1),axis=1)
        if not np.all(np.sort(colors,axis=1)==np.arange(4)):
            raise ValueError("repeated color")
        faces = np.stack([np.delete(ordered,i,axis=1) for i in range(4)],axis=1).reshape(-1,3)
        ix = np.lexsort(faces.T).reshape(-1,2)
        if np.any(faces[ix[:,0]]!=faces[ix[:,1]]) or np.any(ix[:,0]%4!=ix[:,1]%4):
            raise ValueError("unmatched face")
        adj = np.empty(len(faces),np.int32)
        adj[ix] = ix[:,::-1]//4
        adj = adj.reshape(-1,4)
        parity = np.indices(self.shape).sum(axis=0).ravel()
        sign = np.concatenate([(parity+sum(i>j for i,j in combinations(p,2)))%2 for p in permutations(AX)])
        check_ports(adj,sign)
        return adj,sign

    def angles(self,g):
        q = self.edge_map(g)*self.dx**2
        if not np.isfinite(q).all() or q.min()<=0:
            raise ValueError("bad edge")
        y = q.ravel()[self.ids]
        h = np.empty((len(y),3,3))
        for i in AX:
            h[:,i,i] = y[:,i]
        for m,(i,j) in enumerate(combinations(AX,2)):
            h[:,i,j] = h[:,j,i] = (y[:,i]+y[:,j]-y[:,m+3])/2
        det = np.linalg.det(h)
        if (det.min()<=0 or np.any(h[:,0,0]*h[:,1,1]<=h[:,0,1]**2)):
            raise ValueError("invalid tetrahedron")
        U = BARY@np.linalg.inv(h)@BARY.T
        i,j = OPP
        cos = -U[:,i,j]/np.sqrt(U[:,i,i]*U[:,j,j])
        if not np.isfinite(cos).all() or np.max(abs(cos))>=1:
            raise ValueError("degenerate wedge")
        deficit = 2*np.pi-np.bincount(self.ids.ravel(),np.arccos(cos).ravel()).reshape(q.shape)
        return np.sqrt(q),deficit,np.sqrt(det)/6

    def terms(self,g,v,vac):
        if not np.isfinite(g).all() or not np.isfinite(v).all() or not np.allclose(g,sym(g)) or not np.allclose(v,sym(v)):
            raise ValueError("invalid state")
        np.linalg.cholesky(g)
        ell,d,vol = self.angles(g)
        V = self.dx**3*np.sqrt(np.linalg.det(g))
        B = np.linalg.solve(g,v)
        T = (trace(B@B)-trace(B)**2)/8
        return V,B,T,ell,d,vol

    def scalar(self,g,v,vac):
        V,B,T,ell,d,_ = self.terms(g,v,vac)
        return np.sum(V*(T-vac))+np.sum(ell*d)

    def acceleration(self,g,v,vac):
        V,B,T,ell,d,_ = self.terms(g,v,vac)
        tr = trace(B)
        F = (B@B-ext(tr/2)*B+ext((tr**2-3*trace(B@B))/4-2*vac)*EYE)@np.linalg.inv(g)
        F += ext(4/V)*self.edge_map(self.dx**2*d/(2*ell),True)
        return sym(g@F@g-ext(.5*trace(g@F))*g)

    def step(self,g,v,vac,dt):
        def rhs(x):
            return np.stack((x[1],self.acceleration(x[0],x[1],vac)))
        state = np.stack((g,v))
        a = rhs(state)
        b = rhs(state+dt*a/2)
        c = rhs(state+dt*b/2)
        d = rhs(state+dt*c)
        return state+(dt/6)*(a+2*b+2*c+d)

    def readings(self,g,v,vac):
        V,B,T,ell,d,tet = self.terms(g,v,vac)
        R = (ell*d).sum(axis=-1)/2
        for i,m in enumerate(DIRECTIONS):
            R += np.roll(ell[...,i]*d[...,i],tuple(-m),axis=AX)/2
        H = trace(B)/6
        sigma = B/2-ext(H)*EYE
        return dict(cells=len(tet),V=V.sum(),tet_volume=tet.sum(),max_deficit=abs(d).max(),
                    balance=np.max(abs(T+vac-R/V)),energy=(V*(T+vac)-R).sum(),
                    mean_rate=(V*H).sum()/V.sum(),min_rate=H.min(),max_rate=H.max(),
                    max_shear=np.sqrt(np.max(np.maximum(0,trace(sigma@sigma)))))
