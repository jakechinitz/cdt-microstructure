"""Offline torus instruments. No sampling code."""
import sys,os,json,hashlib,gzip,math,itertools
from pathlib import Path
here=Path(__file__).resolve().parent
old=here.parents[1]/'Graviton campaign 2026-12-10'
sys.path[:0]=[str(here.parent/'H spectral dimension'),str(old/'chart_from_geometry'),str(old/'pilot_package/tools_for_reading'),str(here.parents[1]/'cdt_tt_protocol')]
import measure as guard
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.linalg import eigvalsh
import rechart as rc
import t3_cdt_protocol as orig
def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(name,obj):
    data=(json.dumps(obj,default=lambda q:q.tolist(),allow_nan=False,indent=1)+'\n').encode()
    p=here/name
    if p.exists():
        prior=json.loads(p.read_bytes());now=json.loads(data)
        if name.startswith('audit_'):
            prior.pop('peak_MiB');now.pop('peak_MiB')
        assert prior==now
    else:
        with p.open('xb') as f:f.write(data)
def cycles(n,E,W):
    # Integral of each edge label over the fundamental cycles of one tree.
    adj=[[] for _ in range(n)]
    for j,(a,b) in enumerate(E.tolist()):
        adj[a].append((b,j,1));adj[b].append((a,j,-1))
    f=np.zeros((n,W.shape[1]),np.int64)
    seen={0};stack=[0]
    while stack:
        a=stack.pop()
        for b,j,s in adj[a]:
            if b not in seen:
                seen.add(b);stack.append(b);f[b]=f[a]+s*W[j]
    assert len(seen)==n
    return W+f[E[:,0]]-f[E[:,1]]
def index3(c):
    # Exact index of row lattice by integer unimodular row elimination.
    A=[list(r) for r in set(map(tuple,c.tolist())) if any(r)]
    m=1
    for j in range(3):
        if not A:return 0
        for k in range(1,len(A)):
            while A[k][j]:
                q=A[0][j]//A[k][j]
                A[0],A[k]=A[k],[x-q*y for x,y in zip(A[0],A[k])]
        m*=abs(A[0][j]);A=A[1:]
        if not m:return 0
    return m
def global_forms(n,E,T,t,K):
    labels,rels,ng=rc.winding_classes(n,E,T)
    ker=rc.integer_kernel(list({tuple(sorted(r.items())):r for r in rels}.values()),ng)
    assert len(ker)==4
    W=np.zeros((len(E),4),np.int64)
    for j,r in enumerate(labels):
        for g,w in r.items():
            for a in range(4):W[j,a]+=w*ker[a][g]
    dt=t[E[:,1]]-t[E[:,0]];step=(dt+K//2)%K-K//2
    assert abs(step).max()==1
    time=(step-dt)//K
    c=cycles(n,E,np.column_stack((W,time)))
    m=np.rint(np.linalg.lstsq(c[:,:4],c[:,4],rcond=None)[0]).astype(np.int64)
    assert np.array_equal(c[:,:4]@m,c[:,4]) and math.gcd(*map(int,m))==1
    U=rc.unimodular_completion(m)
    assert np.array_equal(U[3],m) and abs(round(np.linalg.det(U)))==1
    W=W@U[:3].T
    assert np.max(abs(W[T[:,0]]+W[T[:,1]]-W[T[:,2]]))==0
    return W,ng
def energy(n,E,T,W,direct=False):
    key=E[:,0]*n+E[:,1];assert np.all(np.diff(key)>0)
    pairs=np.triu_indices(4,1)
    faces=T[:,pairs[0]]*n+T[:,pairs[1]]
    loc=np.searchsorted(key,faces)
    assert np.array_equal(key[loc],faces)
    order=np.bincount(loc.ravel(),minlength=len(E))
    assert min(order)>=3
    B=sp.csr_matrix((np.tile([-1.,1.],len(E)),E.ravel(),2*np.arange(len(E)+1)),shape=(len(E),n))[:,1:]
    weight=order/(12*np.sqrt(2.))
    A=B.T@sp.diags(weight)
    y=W+B@spsolve((A@B).tocsc(),-(A@W))
    residual=np.linalg.norm(A@y)/max(np.linalg.norm(A@W),1e-15)
    assert residual<1e-8
    M=y.T@(weight[:,None]*y)
    M=.5*(M+M.T)
    assert np.linalg.eigvalsh(M).min()>0
    if direct:
        z=np.zeros((len(T),4,3));z[:,1:]=y[loc[:,:3]]
        assert abs(z[:,pairs[1]]-z[:,pairs[0]]-y[loc]).max()<1e-8
        reference=np.einsum('nia,ij,njb->ab',z,orig.K_LOCAL,z)
        assert np.allclose(reference,M,atol=1e-9,rtol=1e-9)
    return M,residual
def shape(M):return M/np.linalg.det(M)**(1/3)
def ds(A,B):return float(np.sum(np.log(eigvalsh(shape(B),shape(A)))**2))
def local(n,E,W,T):
    ids=np.unique(T);k=len(ids)
    assert np.array_equal(ids,np.unique(E))
    return k,np.searchsorted(ids,E),np.searchsorted(ids,T),W
def relabel(k,e,T,W):
    perm=np.arange(k-1,-1,-1)
    r=perm[e][:,::-1]
    o=np.lexsort(r.T[::-1])
    return energy(k,r[o],np.sort(perm[T],1),-W[o])[0]
def slabel(E,W):
    return np.all(cycles(int(E.max())+1,E,W)==0)
def archived(sw):
    guard.gate()
    p=old/'chart_lifetime_evidence'/f'L6H1_snapshot_{sw}.json.gz'
    # Parse just the leading time and simplex tables. No saved chart is read.
    with gzip.open(p) as f:
        b=b''
        while b', "nbr":' not in b[-150000:]:
            row=f.read(131072)
            assert row and len(b)<20000000
            b+=row
        d=json.loads(b.split(b', "nbr":')[0]+b'}')
    del b
    K=int(d['K']);assert K==16
    vid=np.array(sorted(map(int,d['vtime'])))
    t=np.array([d['vtime'][str(i)] for i in vid])
    n=len(vid)
    P=np.sort(np.searchsorted(vid,np.array(list(d['pent'].values()))),axis=1)
    del d
    def tuples(r):
        key=np.unique(np.concatenate([sum(P[:,a]*n**(r-1-j) for j,a in enumerate(ix)) for ix in itertools.combinations(range(5),r)]))
        return np.stack(np.unravel_index(key,(n,)*r),1)
    E=tuples(2);tri=tuples(3)
    a,b,c=tri.T;key=E[:,0]*n+E[:,1]
    T=np.searchsorted(key,np.column_stack([a*n+b,b*n+c,a*n+c]))
    del tri,a,b,c,key
    W,ng=global_forms(n,E,T,t,K);del T
    tp=t[P];lo=np.where(np.ptp(tp,1)>1,tp.max(1),tp.min(1));bot=tp==lo[:,None]
    mask=bot.sum(1)==4
    tet=P[mask][bot[mask]].reshape(-1,4)
    layers=lo[mask];n41=2*len(tet)
    assert n41==sum(np.isin(bot.sum(1),[1,4]))
    ratios=[n/n41,(len(P)-n41)/n41]
    match=(.158777<=ratios[0]<=.161984 and 1.239248<=ratios[1]<=1.289829)
    # Archive is explicitly barred from stiffness fits, even if a density happens to match.
    H=np.array([[1,1,0],[0,1,-1],[0,0,1]])
    mats=[];rows=[]
    for j in range(K):
        ix=np.where((t[E]==j).all(1))[0]
        k,e,L,w=local(n,E[ix],W[ix],tet[layers==j])
        z=cycles(k,e,w);idx=index3(z)
        assert idx==1
        # Check a labelled representative against the fixed full-history periods.
        f=np.arange(k*3).reshape(k,3)%7
        g=w+f[e[:,1]]-f[e[:,0]]
        assert slabel(e,g-w) and not slabel(e,g@H-w)
        m,res=energy(k,e,L,w,True)
        m2=energy(k,e,L,g@H)[0];m3=relabel(k,e,L,w)
        assert np.allclose(m2,H.T@m@H,atol=1e-8,rtol=1e-8)
        mats.append((m,m2,m3))
        rows.append(dict(layer=j,N3=len(L),index=idx,distinct=len(np.unique(z,axis=0)),residual=res))
    err=0.
    for j in range(K):
        s=np.array([ds(a,b) for a,b in zip(mats[j-1],mats[j])])
        err=max(err,float(abs(s-s[0]).max()/(1+s[0])))
    assert err<1e-8
    info=dict(sweeps=sw,source=sha(p),N41=n41,N0=n,N32=len(P)-n41,densities=ratios,match=match,generators=ng,rank=4,
              layers=rows,worst_error=err,peak_MiB=guard.mem())
    print(sw,n41,ratios,'layers',len(rows),'max distinct',max(x['distinct'] for x in rows),'err',err,guard.mem(),flush=True)
    save(f'audit_{sw}.json',info)
if __name__=='__main__':
    job=guard.limit()
    for when in [1000,2500,6000]:archived(when)
