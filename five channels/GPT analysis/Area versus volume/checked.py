"""Crossings and metric tubes on closed tetrahedral slices. CPU only, no simulation."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import numpy as np, math, sys, heapq, csv, time
from itertools import combinations,product,permutations
from collections import defaultdict
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.sparse.csgraph import breadth_first_order,connected_components
from scipy.spatial import ConvexHull
from scipy.spatial.distance import cdist
from numba import njit
out=Path(__file__).resolve().parent
H=np.array([.02,.25,.5,1.])
REG=np.array([[0.,0.,0.],[1,0,0],[.5,math.sqrt(.75),0],[.5,math.sqrt(1/12),math.sqrt(2/3)]])
FLAT=np.array([[0.,0.,0.],[1,0,0],[1,1,0],[1,1,1]])
def structure(tet):
    n=len(tet)
    faces=np.sort(tet[:,[[i for i in range(4) if i!=j] for j in range(4)]].reshape(-1,3),axis=1)
    _,inv,count=np.unique(faces,axis=0,return_inverse=True,return_counts=True)
    assert np.all(count==2)
    pairs=np.argsort(inv.ravel()).reshape(-1,2)
    twin=np.empty(4*n,np.int64)
    twin[pairs.ravel()]=pairs[:,::-1].ravel()
    nb=(twin//4).reshape(n,4)
    assert (nb!=np.arange(n)[:,None]).all()
    perm=(tet[nb][:,:,:,None]==tet[:,None,None,:]).argmax(axis=-1)
    perm.reshape(-1,4)[np.arange(4*n),twin%4]=np.arange(4*n)%4
    assert (np.sort(perm,axis=-1)==np.arange(4)).all()
    graph=csr_matrix((np.ones(4*n),nb.ravel(),np.arange(0,4*n+1,4)),shape=(n,n))
    assert connected_components(graph,directed=False)[0]==1
    return nb,perm,graph,faces

def topology(f):
    edge=defaultdict(list)
    star=defaultdict(set)
    for i,tri in enumerate(f.tolist()):
        for e in combinations(tri,2): edge[e].append(i)
        for v in tri: star[v].add(i)
    adj=[set() for _ in f]
    for e,l in edge.items():
        for i in l:adj[i].update(l)
    def components(ids):
        a=set(ids);n=0
        while a:
            n+=1;stack=[a.pop()]
            while stack:
                add=adj[stack.pop()]&a
                a-=add;stack.extend(add)
        return n
    return dict(bad_edge=sum(len(l)!=2 for l in edge.values()),bad_vertex=sum(components(l)>1 for l in star.values()),
                components=components(range(len(f))),chi=len(star)-len(edge)+len(f))

@njit
def rays(nb,perm,labels,start,ps,ds,ll):
    # Permutations map positions on the new simplex to the preceding one.
    nc=labels.shape[1];flips=np.zeros((len(ll),nc));total=flips.copy()
    for j in range(len(start)):
        b=ps[j].copy();d=ds[j].copy();last=int(start[j]);t=0.
        for k in range(len(ll)):
            while True:
                h=1.e12;f=-1
                for i in range(4):
                    if d[i]<0 and -b[i]/d[i]<h:
                        h=-b[i]/d[i];f=i
                if t+h>ll[k]:break
                assert h>=-1.e-10 and f!=-1
                t+=h
                nxt=nb[last,f]
                for a in range(nc):
                    total[k,a]+=labels[last,a]!=labels[nxt,a]
                for i in range(4):b[i]+=d[i]*h
                b[f]=0.
                df=d[f]
                for i in range(4):d[i]+=df*(2./3.)
                d[f]=-df
                p=perm[last,f]
                b=b[p];d=d[p];last=nxt
            for a in range(nc): flips[k,a]+=labels[start[j],a]!=labels[last,a]
    return flips/len(start),total/len(start)

def mesh(tet,xyz,order):
    # Identify barycentric grid points exactly by their sorted multisets of vertex IDs.
    multi=np.array([x for x in product(range(order+1),repeat=4) if sum(x)==order])
    bary=multi/order
    idx=np.array([np.repeat(np.arange(4),x) for x in multi])
    keys=np.sort(tet[:,idx].reshape(-1,order),axis=1)
    _,gi,cnt=np.unique(keys,axis=0,return_inverse=True,return_counts=True)
    ids=gi.ravel().reshape(len(tet),-1).copy()
    loc=np.argsort(ids.ravel())
    off=np.r_[0,np.cumsum(cnt)]
    z=bary@xyz
    alt=1/np.linalg.norm(np.linalg.inv(np.column_stack([xyz,np.ones(4)]))[:3],axis=0)
    return ids,loc,off,cdist(z,z),z,alt,bary

@njit
def tube(ids,loc,off,dist,z,alt,bary,cut,starts,pp,pos,hs):
    # Edge weights are exact Euclidean lengths of in-tetrahedron segments.
    # Seed every incident tetrahedron with exact distances to each cut facet.
    dt=np.full(len(off)-1,99.);k=ids.shape[1]; limit=hs[-1]
    for i in range(len(ids)):
        for a in range(4):
            if cut[i,a]:
                for p in range(k):
                    g=ids[i,p]
                    dt[g]=min(dt[g],alt[a]*bary[p,a])
    Q=[(dt[g],g) for g in range(len(dt)) if dt[g]<limit]
    heapq.heapify(Q)
    while Q:
        val,g=heapq.heappop(Q)
        if val>dt[g]:continue
        for j in range(off[g],off[g+1]):
            cell=loc[j]//k;m=loc[j]%k
            for p in range(k):
                new=val+dist[m,p]
                a=ids[cell,p]
                if new<limit and new<dt[a]:
                    dt[a]=new;heapq.heappush(Q,(new,a))
    acc=np.zeros(len(hs))
    for j in range(len(starts)):
        cell=starts[j];best=99.
        for f in range(4):
            if cut[cell,f]:best=min(best,pp[j,f]*alt[f])
        for p in range(k):
            w=dt[ids[cell,p]]
            if w>=best or w>=limit:continue
            tmp=0.
            for a in range(3):tmp+=(pos[j,a]-z[p,a])**2
            best=min(best,w+math.sqrt(tmp))
        for a in range(len(hs)):acc[a]+=best<=hs[a]
    return acc/len(starts)

def surfaces(g,rng):
    n=g.shape[0]
    w,U=eigsh(g,k=2,which='LA',v0=rng.normal(size=n),tol=1.e-9)
    assert abs(w[-1]-4)<1.e-7
    mask=np.zeros((n,4),bool);mask[U[:,0].argsort()[:n//2],0]=True
    for j in range(1,4):
        ids=breadth_first_order(g,int(rng.integers(n)),return_predecessors=False)
        mask[ids[:round(.3*n)],j]=True
    return mask,['spectral','ball1','ball2','ball3']

def torus(N=12):
    t=[];lab=[];base=[]
    for xyz in product(range(N),repeat=3):
        for perm in permutations(range(3)):
            coord=np.array(xyz)+np.vstack([np.zeros(3,int),np.eye(3,dtype=int)[list(perm)].cumsum(0)])
            t.append(np.ravel_multi_index((coord%N).T,(N,)*3))
            lab.append([xyz[0]<N//2,sum(xyz[:2])%N<N//2])
            base.append(coord)
    return np.array(t),np.array(lab),np.array(base)

def round600():
    pts=[np.eye(4)[i]*s for i in range(4) for s in [-1,1]]
    pts+=list(np.array(list(product([-.5,.5],repeat=4))))
    phi=(1+math.sqrt(5))/2
    for p in permutations(range(4)):
        if sum(p[i]>p[j] for i,j in combinations(range(4),2))%2:continue
        for a,b,c in product([-1,1],repeat=3):
            pts.append(np.array([0,a/2,b*phi/2,c/(2*phi)])[list(p)])
    v=np.array(pts)*phi
    t=ConvexHull(v).simplices.astype(np.int64)
    assert len(t)==600 and all(np.allclose(np.linalg.norm(v[t[:,i]]-v[t[:,j]],axis=1),1) for i,j in combinations(range(4),2))
    level=v[t].mean(1)@np.array([1,.37,.153,.071])
    return t,(level>0)[:,None]

def probe(tet,seed,orders,lab=None,names=None,base=None,nray=60000):
    rng=np.random.default_rng(seed)
    xyz=REG if base is None else FLAT
    V=abs(np.linalg.det(xyz[1:]))*len(tet)/6
    nb,perm,g,fac=structure(tet)
    if lab is None: lab,names=surfaces(g,rng)
    starts=rng.integers(len(tet),size=nray)
    pp=rng.dirichlet(np.ones(4),size=nray)
    pos=pp@xyz
    u=rng.normal(size=(nray,3));u/=np.linalg.norm(u,axis=1)[:,None]
    if base is None:
        ds=np.column_stack((u,np.zeros(nray)))@np.linalg.inv(np.column_stack((xyz,np.ones(4))))
        flips,intervals=rays(nb,perm,lab,starts,pp,ds,2*H)
        total=intervals.cumsum(axis=0)
        assert np.all(total+1e-12>=flips)
    else:
        # Independent flat endpoint calculation with the periodic embedding.
        x=np.einsum('ij,ijk->ik',pp,base[starts])
        N=12
        flips=[]
        for h in H:
            y=np.floor(x+2*h*u).astype(int)
            tail=np.column_stack([y[:,0]%N<N//2,(y[:,0]+y[:,1])%N<N//2])
            flips.append((tail!=lab[starts]).mean(0))
        flips=np.array(flips);total=np.full_like(flips,np.nan)
    masks=[];rows=[]
    for j,name in enumerate(names):
        cut=(lab[:,j,None]!=lab[nb,j])
        chosen=(cut & lab[:,j,None]).ravel()
        f=fac[chosen]
        assert len(f)*2==cut.sum()
        A=len(f)*(math.sqrt(3)/4 if base is None else .5)
        rows.append(dict(cut=name,n=len(tet),nf=len(f),V=V,A=A,hmax=V/(2*A),
                         **topology(f)))
        masks.append(cut)
    for order in orders:
        M=mesh(tet,xyz,order)
        for j,cut in enumerate(masks):
            P=tube(*M,cut,starts,pp,pos,H)
            for i,h in enumerate(H):
                rows[j][f'tube{order}_{i}']=rows[j]['hmax']*P[i]/h
    for j,row in enumerate(rows):
        for i,h in enumerate(H):
            row[f'ray_{i}']=2*row['hmax']*flips[i,j]/h
            row[f'flux_{i}']=2*row['hmax']*total[i,j]/h
    return rows

def slices(file):
    with np.load(file) as z:
        v=z['v'][:,1];q=z['p'][:,1:6]
    tv=v[q]
    # Four equal times define a spatial tetrahedron. Count each from both adjacent slabs.
    assert np.all((np.sort(tv)[:,1:]==np.sort(tv)[:,:-1]).sum(1)==3)
    sets=[]
    for i in range(5):
        sub=np.delete(q,i,axis=1)
        sets.append(np.sort(sub[np.ptp(v[sub],axis=1)==0],axis=1))
    t,c=np.unique(np.vstack(sets),axis=0,return_counts=True)
    assert np.all(c==2)
    ids=v[t[:,0]];order=np.bincount(ids).argsort(kind='stable')[::-1]
    return [(i,t[ids==i]) for i in order[:3]]

def inputs():
    root=Path('C:/cdt_phase_test')
    for size,path in [(16,'ordinary5_Fresh16kFrozen01/measurement'),(32,'ordinary5_Grown32k01/measurement'),(64,'exchange5_Ofresh200k01')]:
        for j in range(2):
            for k in range(110000,200001,10000):
                target=k if size!=64 else k//4+250
                folder=max(d for d in (root/path).glob('block_*') if d.name<='block_%08d'%target)
                sw=int(folder.name.split('_')[1])
                if size==64:sw=(sw-250)*4
                assert 0<=k-sw<500
                yield size,j,sw,folder/(str(j)+'.npz')

def write(file,rows):
    with (out/file).open('x',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        wr.writeheader();wr.writerows(rows)
if __name__=='__main__':
    now=time.time()
    if sys.argv[1]=='controls':
        t,l=round600()
        rows=probe(t,20261229,[2,3,5],l,['600cell'],nray=300000)
        print(rows,flush=True)
        t,l,b=torus()
        flat=probe(t,20261230,[2,3,5],l,['plane','stairs'],b,nray=300000)
        print(flat,flush=True)
        write('controls_checked.csv',rows+flat)
    if sys.argv[1]=='webs':
        rows=[]
        for k,(size,j,sw,file) in enumerate(inputs()):
            for i,(sl,t) in enumerate(slices(file)):
                ords=[2,3,5] if i==0 and k%10 in (0,9) else [3]
                result=probe(t,20261229+100+k*3+i,ords)
                rows.extend(dict(size=size,slot=j,sweep=sw,layer=sl,rank=i,**r) for r in result)
            print(k,size,j,sw,len(rows),round(time.time()-now,1),flush=True)
            if k%10==9:write(f'webs{size}_{j}.csv',rows[-120:])
    print('seconds',time.time()-now)
