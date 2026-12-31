"""Fixed-length source construction on archived spherical geometries."""
import sys
from pathlib import Path
work=Path(__file__).resolve().parent
sys.path[:0]=[str(work.parent/'Boundary'/'Randomized'),str(work.parent)]
from moves import *
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
use()
def archived(i,k):
    path=root/f'block_{k:08d}'
    q=json.loads((path/'verified.json').read_bytes())
    j=q['items'][i]
    f=path/f'{i}.npz'
    assert q['epoch']==k and j['file']==f.name and j['state']['id']==i and sha(f)==j['sha256']
    with np.load(f) as z:data=tuple(z[s].copy() for s in 'hvp')
    g=api.Geometry(data);g.audit()
    assert all(v==j['state'][key] for key,v in g.info().items() if key in j['state'])
    return data,j['sha256']
def adj(v,n,multi=False):
    a,b=np.triu_indices(v.shape[1],1)
    i,j=v[:,a].ravel(),v[:,b].ravel()
    L=coo_matrix((np.ones(len(i)),(i,j)),shape=(n,n)).tocsr()
    L=L+L.T
    if not multi:L.data[:]=1.
    return L
def solve(a,mask,marks):
    assert len(marks)==sum(mask)
    L=diags(a.sum(1).A1)-a
    y=np.empty((len(mask),marks.shape[1]));y[mask]=marks
    y[~mask]=spsolve(L[~mask][:,~mask].tocsc(),a[~mask][:,mask]@marks)
    assert np.max(abs((L@y)[~mask]))<1.e-7
    return y,y.T@(L@y)
def spatial(v,t):
    l,nt,w,_=index(v,t,40)
    return l,nt,w
def prepare(data,seed):
    h,a,b=data;v=b[:,1:6];t=a[:,1];n=len(a)
    rng=np.random.default_rng(seed)
    l,nt,w=spatial(v,t)
    peak=int(np.argmax(np.bincount(l[nt==4],minlength=40)))
    layers=(peak+np.arange(-3,3))%40
    net=adj(v,n)
    x=rng.normal(size=(n,3))
    for _ in range(4):x=.5*(x+net@x/net.sum(1).A)
    mask=np.zeros(n,dtype=bool)
    for k in layers:
        ids=np.flatnonzero(t==k)
        te=w[(l==k)&(nt==4),:4]
        take=rng.choice(ids,len(ids)//4,replace=False);mask[take]=True
        a0=adj(np.searchsorted(ids,te),len(ids))
        H=x[take]-x[take].mean(0)
        H=H@np.linalg.inv(np.linalg.cholesky(H.T@H/len(H))).T
        x[take]=H
        y,_=solve(a0,mask[ids],x[ids[mask[ids]],:2])
        x[ids,:2]=y
        x[ids,2]=(x[ids,2]-x[ids,2].mean())/x[ids,2].std()
    candidates=[]
    for k in layers:
        if k==0:continue
        sub=np.flatnonzero((l==k)|(l==(k-1)%40))
        st=defaultdict(list)
        for idx,row in zip(sub,v[sub].tolist()):
            for r,s in combinations([r for r in row if t[r]==k],2):
                st[tuple(sorted((r,s)))].append((idx,[z for z in row if z!=r and z!=s]))
        for (r,s),L in st.items():
            if mask[r] or mask[s] or len(L)%2:continue
            pts=sorted({z for _,row in L for z in row if t[z]==k})
            if len(pts)!=4:continue
            for u,z in combinations(pts,2):
                if mask[u] or mask[z] or (u,z) in st:continue
                R=[{tuple(sorted(j for j in row if j!=p)) for _,row in L if p in row} for p in [u,z]]
                if R[0]!=R[1] or len(R[0])*2!=len(L):continue
                corners=[r,s,u,z]
                candidates.append((corners,[j for j,_ in L]))
    bad=set();used=set();disk=[]
    for j in rng.permutation(len(candidates)):
        m,star=candidates[j]
        if bad.intersection(m) or used.intersection(star):continue
        disk.append(m);bad.update(m);used.update(star)
    disk=np.array(disk,dtype=int)
    assert len(disk)>0 and not mask[disk].any()
    return dict(layers=layers,peak=peak,mask=mask,x=x,disk=disk,raw=len(candidates),t=t)
def sources(z,seed):
    x=z['x'];d=z['disk'];t=z['t']
    r,s,u,w=d.T
    def dy(q):
        i,j=q[:,:2].T
        return np.stack([i*i-j*j,2*i*j,i*i+j*j],axis=1)
    U=dy(x[r]-x[s])-dy(x[u]-x[w])
    ang=2*np.pi*((t[r]-z['peak']+20)%40-20)/6
    rng=np.random.default_rng(seed)
    signs=rng.choice([-1,1],len(r))
    for which in ['time','space']:
        phase=np.cos(ang)
        if which=='space':phase*=np.cos(x[d,2].mean(1))
        for a,name in enumerate(['plus','cross','trace','sham']):
            sig=phase*(U[:,a] if a<3 else signs)
            yield which,name,sig>=0
def canonical(v):
    c=np.sort(v,1)
    return c[np.lexsort(c.T)]
def build(data,z,order,full_reverse=False):
    h,m,p=data;g=api.Geometry(data)
    keys=m[z['disk'][order],0];before=g.info()
    for r,s,u,w in keys:force(g,r,s,u)
    g.audit()
    after=g.info()
    assert all(before[k]==after[k] for k in ('nv','V','N41','N32','N4','N0'))
    _,mp,pp=g.pack()
    assert np.array_equal(m,mp)
    v=pp[:,1:6].copy()
    def types(v):
        k,nt,_=spatial(v,m[:,1])
        return np.bincount(5*k+nt,minlength=200)
    assert np.array_equal(types(v),types(p[:,1:6]))
    for r,s,u,w in keys[::-1]:force(g,u,w,r)
    if full_reverse:g.audit()
    assert np.array_equal(canonical(g.pack()[2][:,1:6]),canonical(p[:,1:6]))
    return v
if __name__=='__main__':
    job=guard.limit()
    data,digest=archived(0,110000)
    z=prepare(data,60421)
    print(z['layers'],len(z['disk']),z['raw'],guard.mem(),flush=True)
    v=build(data,z,np.ones(len(z['disk']),bool))
    print('passed',guard.mem())
