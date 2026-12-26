from pathlib import Path
import sys,os
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'Local split'))
from active import *
from numba import njit
def folder(tag):
    p=here/datetime.now().strftime(tag+'_%Y%m%d_%H%M%S_%f')
    p.mkdir();print(p.name,flush=True);return p
def getrun():
    return json.loads((base/'metric_20261226_113159_388056'/'results.json').read_text())
def stage(n,r):
    return np.count_nonzero(np.indices((n,)*3)%3,axis=0)<=r
def assign(g,l):
    m=3*g.n
    key=np.argsort(g.ix)[np.searchsorted(np.sort(g.ix),l.ids)]
    assert np.array_equal(l.ids,g.ix[key])
    adj=np.vstack([g.N+g.back,g.links])
    return adj,key
@njit(boundscheck=True)
def bfs(adj,ind,ix,dat,n,orig,reps,loc):
    # All sources modulo translation by three parent steps. For each
    # distinct signal, flood only the union of shortest paths to its users.
    N=len(adj);M=len(orig)
    distance=np.zeros(N,np.int32);q=np.empty(N,np.int32)
    done=np.zeros(N,np.int32);edge=np.empty(N,np.int32);marks=np.zeros(N,np.int32)
    hist=np.zeros(160,np.int64);power=np.zeros(160)
    cnt=np.zeros((M,4),np.int64);mult=cnt.copy()
    load=np.zeros((160,M,4),np.int32)
    for z in range(M):
        x=orig[z];u=loc[x]
        t=z+1
        q[0]=u;done[u]=t;distance[u]=0;left=ind[x+1]-ind[x]
        end=1;start=0
        for i in range(ind[x],ind[x+1]):marks[loc[ix[i]]]=t
        while left>0:
            a=q[start];start+=1
            for k in range(4):
                b=adj[a,k]
                if done[b]!=t:
                    done[b]=t;distance[b]=distance[a]+1;edge[b]=4*a+k
                    if marks[b]==t:left-=1
                    q[end]=b;end+=1
        for i in range(ind[x],ind[x+1]):
            a=loc[ix[i]];d=distance[a];hist[d]+=1;power[d]+=dat[i]**2
            while a!=u:
                b=edge[a]//4;k=edge[a]%4;j=reps[b];cnt[j,k]+=1
                if marks[a]!=-t:
                    marks[a]=-t;mult[j,k]+=1;load[distance[a],j,k]+=1
                a=b
    return hist,power,cnt,mult,load
def report(n,r,p):
    g=Mesh(stage(n,r));g.check();l=Links(n,p,g.mask)
    adj,key=assign(g,l)
    loc=np.r_[key,key+g.N]
    from scipy.sparse import bmat
    mat=bmat([[None,l.H],[l.HT,None]],format='csr');mat.eliminate_zeros()
    # Canonical port order independent of periodic-id sorting.
    parent=np.indices((n,)*3).reshape(3,-1).T[g.parent]
    px=np.vstack([parent,parent]);sub=np.tile(g.sub,2)
    group=np.stack([*(px%3).T,sub,np.arange(2*g.N)//g.N],axis=1)
    _,rep,classes=np.unique(group,axis=0,return_inverse=True,return_index=True)
    rel=(px[adj]-px[:,None,:]+1)%n-1
    order=(((rel[:,:,0]*3+rel[:,:,1])*3+rel[:,:,2])*27+sub[adj])
    adj=np.take_along_axis(adj,order.argsort(axis=1),axis=1)
    assert np.array_equal(classes[adj],classes[adj[rep]][classes])
    hist,powr,cnt,mult,load=bfs(adj,mat.indptr,mat.indices,mat.data,n,np.argsort(loc)[rep],classes,loc)
    h=hist.nonzero()[0][-1];layers=load[1:h+1].max(axis=(1,2))
    # Axis-aligned slab rank using independent transverse lines of coefficients.
    # The identity and shifts on the other axes cannot cross the cut.
    face=[]
    D=l.Q.T@np.roll(l.Q,1,axis=0)
    for shift in range(3):
        inside=(parent[:,0]-shift)%n<n//2
        channels=int((inside[g.links]!=inside[:,None]).sum())
        rank=0
        for y in range(3*n):
            for z in range(3*n):
                x=l.xyz[(l.xyz[:,1]==y)&(l.xyz[:,2]==z),0]
                left=(x//3-shift)%n<n//2
                if len(x) and left.any() and not left.all():
                    for w in [left,~left]:rank+=np.linalg.matrix_rank(D[np.ix_(x[w],x[~w])],tol=1.e-10)
        face.append(dict(shift=shift,rank=rank,channels=channels,rounds=int(np.ceil(rank/channels))))
    return dict(n=n,p=p,radius=r,sites=2*g.N,degree=int(np.diff(mat.indptr).max()),max_hops=int(h),
         mean_hops=float(hist@np.arange(160)/hist.sum()),nonlocal_fraction=float(1-hist[1]/hist.sum()),
         nonlocal_squared=float(1-powr[1]/powr.sum()),unicast=int(cnt.max()),multicast=int(mult.max()),
         depth_schedule=int(layers.sum()),layers=layers.tolist(),cuts=face)
if __name__=='__main__':
    out=folder('traffic')
    for p in map(int,sys.argv[1:]):
        for r in range(-1,4):
            d=report(9,r,p);save(out/f'p{p}r{r}.json',d)
            print(list(d.values())[:12],max(x['rounds'] for x in d['cuts']),flush=True)
