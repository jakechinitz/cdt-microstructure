"""A matched fixed-count move on the 3D web. Flags=four-port cells."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'Readiness'))
from crossing import *
from collections import Counter
from itertools import permutations,combinations
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from patch import geometry

octa=np.array([[0,0,0],[1,1,0],[1,0,0],[0,1,0],[1,1,1],[0,0,-1]])
old=np.array([[0,1,x,y] for x in (2,3) for y in (4,5)])
new=np.array([[2,3,x,y] for x in (0,1) for y in (4,5)])
def check(x,msg):
    if not x:raise ValueError(msg)
def setup(n,at):
    T=Web(n,n).cells
    packed={tuple(sorted(t)):i for i,t in enumerate(T)}
    patches=[]
    for a in at:
        ids=np.ravel_multi_index(tuple((octa+a).T),(n,)*3,mode='wrap')
        p=np.array([packed[tuple(sorted(t))] for t in ids[old]])
        patches.append((p,ids[new]))
    check(len(np.unique(np.concatenate([p for p,_ in patches])))==len(at)*4,'overlap')
    U=T.copy()
    for p,m in patches:U[p]=m
    return T,U

def flagweb(T):
    # A flag is an ordering of a tetrahedron. Port j changes just its j-face.
    # Its color is the dimension of that face. ID parity is the orientation.
    orders=np.array(list(permutations(range(4))))
    ids=np.arange(len(T)*24,dtype=np.int32)
    v=T[:,orders].reshape(-1,4)
    target=np.empty((len(v),4),np.int32)
    for j in range(3):
        m=orders.copy();m[:,[j,j+1]]=m[:,[j+1,j]]
        switch=(m[:,None,:]==orders[None,:,:]).all(2).argmax(1)
        target[:,j]=ids.reshape(-1,24)[:,switch].ravel()
    faces=v[:,:3]
    ix=np.lexsort(faces.T).reshape(-1,2)
    check((faces[ix[:,0]]==faces[ix[:,1]]).all(),'boundary mismatch')
    check(not np.any(np.all(faces[ix[1:,0]]==faces[ix[:-1,0]],axis=1)),'multiply glued')
    target[ix,3]=ix[:,::-1]
    # Bipartition colored by orientation. Detect odd cycles explicitly.
    sign=np.full(len(v),-1,dtype=np.int8)
    edge=np.array([0]);sign[0]=0
    while len(edge):
        nxt=np.unique(target[edge])
        nxt=nxt[sign[nxt]<0]
        sign[nxt]=1-sign[edge[0]]
        edge=nxt
    check(not (sign<0).any(),'disconnected')
    check_ports(target,sign)
    return target,sign

def rings(a):
    # Distribution of alternating port cycles is invariant under cell renumbering.
    out=Counter()
    for i,j in combinations(range(4),2):
        b=a[:,[i,j]]
        g=csr_matrix((np.ones(b.size,np.int8),b.ravel(),np.arange(0,b.size+1,2)),shape=(len(b),len(b)))
        _,ix=connected_components(g,directed=False)
        out.update(int(x) for x in np.bincount(ix))
    return dict(sorted(out.items()))

def transition(T,U):
    a,s=flagweb(T)
    b,q=flagweb(U)
    M=np.repeat((T!=U).any(axis=1),24)
    # Match flags at fixed boundary ports, then internal IDs within each orientation.
    if s[~M][0]!=q[~M][0]:q=1-q
    order=np.full(len(s),-1)
    order[~M]=np.where(~M)[0]
    for j in range(4):
        o=np.where((~M)&M[b[:,j]])[0]
        check(np.array_equal(o,np.where((~M)&M[a[:,j]])[0]),'different outside')
        order[b[o,j]]=a[o,j]
    for color in (0,1):
        x=np.where((q==color)&(order<0))[0]
        y=np.setdiff1d(np.where((s==color)&M)[0],order)
        check(len(x)==len(y),'orientation mismatch')
        order[x]=y
    check(np.array_equal(np.sort(order),np.arange(len(s))),'bad ID permutation')
    check(np.array_equal(s[order],q),'changed mirror kind')
    c=np.empty_like(b);c[order]=order[b]
    check_ports(c,s)
    check(np.array_equal(c[~M],a[~M]),'changed outside')
    delta=np.argwhere((c!=a)&(s[:,None]==0))
    # Reconstruct either endpoint by flipping the list of changed bonds.
    def apply(x,y):
        z=x.copy()
        for i,j in delta:z[i,j]=y[i,j];z[y[i,j],j]=i
        check(np.array_equal(z,y),'inverse failed')
        return z
    apply(apply(a,c),a)
    ha,hb=rings(a),rings(c)
    return dict(cells=len(a),active=int(M.sum()),links_changed=len(delta),outside_unchanged=True,
                reverse=True,old_counts=ha,new_counts=hb,distinct=ha!=hb,
                changed_graph_modes=[sum(int(x)**p*v for x,v in h.items()) for p in (2,3) for h in (ha,hb)])

def action(X,Q,P):
    arr=X[:,PAIRS]
    pairs,ids=np.unique(np.sort(arr,axis=2).reshape(-1,2),axis=0,return_inverse=True)
    ids=ids.reshape(-1,6)
    v,T,s,angles=geometry(Q[:,arr[:,:,0],arr[:,:,1]],P[:,arr[:,:,0],arr[:,:,1]])
    ell=np.sqrt(Q[:,pairs[:,0],pairs[:,1]])
    d=np.zeros_like(ell)
    for m,t in enumerate(ids):
        d[:,t]+=angles[:,m]
    # Pi at an outside edge includes the shared boundary term. The single inner
    # edge receives 2 pi. Boundary values cancel between triangulations.
    inner=np.where(np.bincount(ids.ravel())==4)[0]
    check(len(inner)==1,'diagonal count')
    d=np.pi-d;d[:,inner]+=np.pi
    R=(ell*d).sum(axis=1)
    return v.sum(axis=1),(v*T).sum(axis=1),R,d[:,inner[0]]

def read_fields(z,L=8.):
    n=z.shape[1]
    h=L/n
    Y=np.zeros((2,n**3,6,6))
    for i,j in combinations(range(6),2):
        d=octa[i]-octa[j]
        a,b=[np.roll(z,tuple(-x),axis=(1,2,3)) for x in (octa[i],octa[j])]
        val=np.einsum('i,...ij,j->...',d,.5*(a+b),d).reshape(2,-1)*h*h
        Y[:,:,i,j]=Y[:,:,j,i]=val
    return Y

def measure(z,L=8.):
    q,p=read_fields(z,L)
    a,t,r,d=action(old,q,p)
    b,u,s,e=action(new,q,p)
    dv=b/a-1
    residual=((u-t)-(s-r))/a
    return dict(n=z.shape[1],patches=len(a),max_volume_change=abs(dv).max(),max_energy_delta=abs(residual).max(),
        rms_delta=np.sqrt(np.mean(residual**2)),max_old_angle=abs(d).max(),max_new_angle=abs(e).max(),
        within_total_screen=int(sum(abs(residual)<.001)),min_new_diagonal=int(sum(q[:,2,3]<q[:,0,1]-1e-12)))
if __name__=='__main__':
    out=here/('switch_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    for n,points in [(4,[[0,0,0]]),(8,[[1,1,1]]),(8,list(np.ndindex(4,4,4)))]:
        r=transition(*setup(n,points))
        print(n,r,flush=True)
        write(out/f'flags_{n}_{len(points)}.json',r)
    flat=np.broadcast_to(EYE,(4,4,4,3,3))
    for case,z in [('flat',np.stack([flat,flat*.27])),('oblique',np.stack([flat-.11,.27*flat-.05]))]:
        r=measure(z);print(case,r)
        write(out/f'{case}.json',r)
    for n in (20,24):
        for j in (0,5):
            z=np.load(here.parent/'Readiness'/'crossing_20261225_214437_058954'/f'n{n}_s4_j{j}.npy')
            r=measure(z);print(j,r)
            write(out/f'state_{n}_{j}.json',r)
