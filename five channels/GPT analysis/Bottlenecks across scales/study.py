"""Read-only analysis of saved spatial triangulations. Use python -B analyze.py controls|sample."""
import os,sys
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
from pathlib import Path
import numpy as np, math, time, json, csv
from itertools import combinations
from collections import defaultdict
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.sparse.csgraph import connected_components
from scipy.linalg import eigh
from scipy.optimize import brentq
from numba import njit
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'Area versus volume'))
import checked as src

def refine(t):
    # Share every edge midpoint. Split the central octahedron on one of three diagonals.
    new=[];mid={};rng=np.random.default_rng(704)
    for cell in t:
        a,b,c,d=rng.permutation(cell)
        ab,ac,ad,bc,bd,cd=[mid.setdefault(tuple(sorted(e)),len(mid)+int(t.max())+1) for e in combinations((a,b,c,d),2)]
        new.extend([(a,ab,ac,ad),(b,ab,bc,bd),(c,ac,bc,cd),(d,ad,bd,cd),
                    (ab,cd,ac,ad),(ab,cd,ad,bd),(ab,cd,bd,bc),(ab,cd,bc,ac)])
    return np.array(new)
def join(t):
    idx=np.arange(t.max()+1)+t.max()+1
    idx[t[0]]=t[0]
    return np.concatenate([t[1:],idx[t[1:]]])
def controls():
    a=src.round600()[0]
    for x,name in [(a,'round'),(refine(a),'refined')]:
        yield name,0,0,0,0,x
        yield 'joined_'+name,0,0,0,0,join(x)
    for N in (5,6,7,8,9):
        yield 'flat'+str(N),0,0,0,0,src.torus(N)[0]
def inherited(p):
    data=json.load(p.open())
    assert abs(data['meta']['couplings']['k0']-3.4215623928143537)<1e-10
    assert abs(data['meta']['couplings']['Delta']-.5849849021308499)<1e-10
    lab={int(k):v for k,v in data['vtime'].items()}
    x=np.array(list(data['pent'].values()),np.int64)
    keys=np.array(sorted(lab))
    v=np.array([lab[k] for k in keys])
    q=np.searchsorted(keys,x)
    assert (keys[q]==x).all()
    tt=v[q]
    assert (np.sum(np.diff(np.sort(tt))==0,axis=1)==3).all()
    faces=[]
    for j in range(5):
        r=np.delete(q,j,axis=1)
        faces.append(np.sort(r[np.ptp(v[r],axis=1)==0],axis=1))
    t,c=np.unique(np.vstack(faces),axis=0,return_counts=True)
    assert np.all(c==2)
    ids=v[t[:,0]]
    return [(i,t[ids==i]) for i in np.bincount(ids).argsort(kind='stable')[::-1][:3]]
def sample():
    for size,slot,sweep,p in src.inputs():
        for rank,(layer,t) in enumerate(src.slices(p)):
            yield str(size)+'k-'+str(slot+1),sweep,rank,layer,str(p),t
    for tag in ('C15','C15B','C40','C40B'):
        root=Path('C:/cdt_phase_test/r5_200k_2026-12-27')/tag/'archive'
        for p in sorted(root.glob('*.json'),key=lambda p:int(p.stem))[-10:]:
            for rank,(layer,t) in enumerate(inherited(p)):
                yield tag,int(p.stem),rank,layer,str(p),t

@njit
def separate(nb,edges):
    n=len(nb)
    left=np.zeros(len(edges),np.int64)
    seen=np.full(n,-1,np.int64)
    buf=np.zeros(n,np.int64)
    forbidden=np.full(n,-1,np.int64)
    for j in range(len(edges)):
        for k in range(4):
            a,b=edges[j,k]
            assert forbidden[a]<0 and forbidden[b]<0
            forbidden[a]=b;forbidden[b]=a
        buf[0]=edges[j,0,0]
        seen[buf[0]]=j
        head=0;tail=1
        while head<tail:
            x=buf[head];head+=1
            for y in nb[x]:
                if seen[y]!=j and forbidden[x]!=y:
                    seen[y]=j;buf[tail]=y;tail+=1
        if tail<n:
            for k in range(4):
                a,b=edges[j,k]
                assert (seen[a]==j)!=(seen[b]==j)
            left[j]=min(tail,n-tail)
        for k in range(4):
            a,b=edges[j,k];forbidden[a]=-1;forbidden[b]=-1
    return left
def necks(t,nb):
    tri=defaultdict(list)
    for i,cell in enumerate(t.tolist()):
        for f in combinations(cell,3):tri[f].append(i)
    common=defaultdict(set)
    for a,b,c in tri:common[a,b].add(c)
    present=set(map(tuple,t.tolist()))
    assert len(present)==len(t) and len(tri)==2*len(t)
    candidates=[]
    for a,b,c in tri:
        for d in common[a,b]&common.get((a,c),set())&common.get((b,c),set()):
            if (a,b,c,d) not in present:
                candidates.append([tri[f] for f in combinations((a,b,c,d),3)])
    return separate(nb,np.asarray(candidates,dtype=np.int64).reshape(-1,4,2))

@njit
def voronoi(nb,seeds):
    # Simultaneous breadth-first search, ties resolved by random seed order.
    label=np.full(len(nb),-1,np.int64)
    Q=np.empty(len(nb),np.int64)
    for j,x in enumerate(seeds):label[x]=j;Q[j]=x
    head=0;tail=len(seeds)
    while head<tail:
        x=Q[head];head+=1
        for y in nb[x]:
            if label[y]<0:
                label[y]=label[x];Q[tail]=y;tail+=1
    assert tail==len(nb)
    return label

def mode(G,mass,rng):
    # L = M^-1/2 (4 M - G) M^-1/2 / 4, with diagonal edges retained.
    r=mass**(-.5)
    S=sp.diags(r)@G@sp.diags(r)/4
    n=len(mass)
    assert np.allclose(np.asarray(G.sum(axis=1)).ravel(),4*mass)
    if n<110:
        w,X=eigh(S.toarray(),subset_by_index=(n-2,n-1))
    else:
        w,X=eigsh(S,k=2,which='LA',v0=rng.standard_normal(n),tol=1e-10)
    assert abs(w[-1]-1)<1e-8 and w[0]<1 and np.linalg.norm(S@X[:,0]-w[0]*X[:,0])<1e-7
    return 1-w[0],X[:,0]*r
def round_faces(n,f):
    radius=(n*np.sqrt(2)/12/(2*np.pi**2))**(1/3)
    z=brentq(lambda t:t-np.sin(t)*np.cos(t)-np.pi*f,0,np.pi)
    return 4*np.pi*(radius*np.sin(z))**2/(np.sqrt(3)/4)
def sweep(u,nb,G,faces,block):
    n=len(u)
    # Whole blocks only. Every distinct block added exactly once.
    ordered=np.argsort(u,kind='stable')
    ix=np.empty(n,int);ix[ordered]=np.arange(n)
    delta=(2*(ix[nb]>ix[:,None]).sum(axis=1)-4)[ordered]
    sizes=np.arange(1,n)
    ok=(sizes*3>=n)&(sizes*3<=2*n)&(block[ordered[:-1]]!=block[ordered[1:]])
    ncut=delta.cumsum()[:-1]
    if not ok.any():return {}
    choices=np.flatnonzero(ok & (ncut==ncut[ok].min()))
    z=choices[np.argmin(abs(sizes[choices]*2-n))]
    take=ix<sizes[z];f=min(take.mean(),1-take.mean())
    cut=take[:,None]&~take[nb]
    nf=cut.sum()
    assert nf==ncut[z]
    stats=src.topology(faces[cut.ravel()])
    regular=stats['bad_edge']==0 and stats['bad_vertex']==0 and stats['components']==1
    return dict(frac=f,nf=nf,area=nf/round_faces(n,f),regular=int(regular),**stats)

def probe(t,index):
    t=np.unique(np.sort(t,axis=1),axis=0)
    n=len(t);nb,_,G,faces=src.structure(t)
    rng=np.random.default_rng(26122900+index)
    counts=necks(t,nb)
    largest=int(max(counts,default=0))
    fine,phi=mode(G,np.ones(n),rng)
    base=dict(n=n,missing=len(counts),neck_count=int((counts>0).sum()),maxpart=largest,largest=largest/n,
              ten=int(largest*10>=n),twenty=int(largest*5>=n),thirty=int(largest*10>=3*n),third=int(largest*3>=n),
              gap=fine,scaled=fine*n**(2/3))
    records=[dict(target=1,rep=0,blocks=n,max_mass=1/n,retain=1.,gap_ratio=1.,
                  **sweep(phi,nb,G,faces,np.arange(n)))]
    for target in (4,16,64):
        m=max(12,round(n/target))
        for rep in range(3):
            labels=voronoi(nb,rng.choice(n,m,replace=False))
            mass=np.bincount(labels,minlength=m).astype(float)
            mean=np.bincount(labels,weights=phi)/mass
            retain=mass@(mean*mean)
            P=sp.csr_matrix((np.ones(n),(np.arange(n),labels)),shape=(n,m))
            coarse,v=mode(P.T@G@P,mass,rng)
            assert -1e-9<=retain<=1+1e-9 and coarse>=fine-1e-8
            rec=sweep(v[labels],nb,G,faces,labels)
            records.append(dict(target=target,rep=rep,blocks=m,max_mass=mass.max()/n,retain=retain,gap_ratio=coarse/fine,**rec))
    return base,records

if __name__=='__main__':
    tag=sys.argv[1]
    assert tag in ('controls','sample')
    rows=[];now=time.time()
    for i,(name,step,rank,layer,path,t) in enumerate(controls() if tag=='controls' else sample()):
        basic,recs=probe(t,i)
        assert basic['n']==len(t)
        if tag=='controls':
            assert basic['largest']==(.5 if name.startswith('joined') else 0.)
        for r in recs:
            rows.append(dict(id=i,branch=name,step=step,rank=rank,layer=layer,path=path,**basic,**r))
        if tag=='controls' or i%15==14:
            print(i,name,len(t),round(basic['largest'],3),round(basic['scaled'],3),
                  [[b,round(np.mean([r.get('area',np.nan) for r in recs if r['target']==b]),2),
                    round(np.mean([r['retain'] for r in recs if r['target']==b]),2)] for b in [1,4,16,64]],round(time.time()-now,2),flush=True)
        if tag=='sample' and i%30==29:
            src.write(out / ('branch_'+name+'.csv'),rows[-300:])
    src.write(out / (tag+'.csv'),rows)
