"""Whole-hump diagnostics, independent of the frozen scorer."""
from point_union import *
from spatial import bfs
def peak_data(a,v,r):
    ids,t=a.T;nv=np.bincount(t);g=np.bincount(v.ravel())
    assert min(nv)>=4 and nv.tolist()==r['nv'] and len(v)==r['N4'] and len(g)==len(a) and len(np.unique(ids))==len(ids)
    ix=np.lexsort((ids,-g,t)); off=np.cumsum(nv)-nv
    pos=ix[off[:,None]+np.arange(4)]
    assert g[pos[:,0]].tolist()==r['O']
    return ids[pos[:,:3]],g[pos]
def stats(n,y,inside=False):
    mask=n>.35*n.max();keep=mask.copy()
    if inside:keep &= np.roll(mask,-1)&np.roll(mask,1)
    log=np.log(y)
    d=log-.5*(np.roll(log,1)+np.roll(log,-1))
    val=float(np.mean(((-1.)**np.arange(len(n))*d)[keep])) if keep.any() else None
    return val,np.flatnonzero(keep).tolist()
def spatial_data(a,v,r,seed):
    K=len(r['nv']);times=a[:,1][v];q=times[:,0]
    tip=(times==(q[:,None]-1)%K).sum(1)==4
    ok=tip|(((times==(q[:,None]+1)%K).sum(1)==1)&((times==q[:,None]).sum(1)==4))
    layer=(q[ok]-tip[ok])%K
    tetra=np.sort(v[ok][times[ok]==layer[:,None]].reshape(-1,4),axis=1)
    n=np.bincount(layer,minlength=K)
    assert len(layer)*2==r['N41'] and v.max()<65536 and min(n)>0
    if 'V' in r:assert (n*2).tolist()==r['V']
    y=np.ones(K);mask=n>.35*n.max()
    for i in np.flatnonzero(mask):
        tt=tetra[layer==i].astype('i8');m=len(tt)
        key=np.stack([((tt[:,u]*65536+tt[:,b])*65536+tt[:,c]) for u,b,c in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]],axis=1).ravel()
        ix=np.argsort(key).reshape(-1,2);assert np.all(key[ix[:,0]]==key[ix[:,1]]) and np.all(np.diff(key[ix[:,0]])>0)
        near=np.empty(len(key),'i4');near[ix]=ix[:,::-1]//4
        orig=np.random.default_rng(seed+1000000*i).choice(m,min(128,m),replace=False)
        y[i]=bfs(near.reshape(-1,4),orig)[3]/m**(1/3)
    D,interior=stats(n,y,True)
    return dict(n=n.tolist(),distance=[float(z) if m else None for z,m in zip(y,mask)],interior=interior,even_D=D)
def compare(a,top,reference):
    ids=reference[:,0]
    return dict(alive=np.isin(ids,a[:,0]).tolist(),leading=(ids==top[:,0]).tolist(),top3=(ids[:,None]==top).any(1).tolist())
def row(a,v,r,top,g,s,ref,baseline,seed):
    detail=spatial_data(a,v,r,seed) if seed is not None else {}
    n=np.array(detail['n']) if detail else np.array(r['V'])//2
    O=g[:,0];P,mask=stats(n,O);Pi,_=stats(n,O,True)
    return dict(top=top.tolist(),orders=g[:,:3].tolist(),tie=np.flatnonzero(g[:,0]==g[:,1]).tolist(),
        mask=mask,early=compare(a,top,ref),baseline=compare(a,top,baseline),orientation=s,even_P=P,
        peak_log100=100*s*P,interior_peak_log100=None if Pi is None else 100*s*Pi,
        distance_log100=None if detail.get('even_D') is None else 100*s*detail['even_D'],**detail)
def h4():
    hist=d.base/'H4';start=int((hist/'start_sweep.txt').read_text())
    data={x['sweep']-start:x for x in map(json.loads,open(hist/'op2_log.jsonl')) if (hist/'snapshots'/('state_%d.json.gz'%x['sweep'])).exists()}
    with open('h4_whole.jsonl','x') as f:
        for k in (10,30,50,70,90,110,150,200,250,300,350,400,460,520,590):
            t=min(data,key=lambda z:(abs(z-k*1000),z));r=data[t]
            a,v,_=old(hist/'snapshots'/('state_%d.json.gz'%r['sweep']),r)
            top,g=peak_data(a,v,r)
            if k==10:
                ref=top.copy()
                times=a[:,1][v];q=times[:,0]
                majority=((times==q[:,None]).sum(1)==4)&((times==(q[:,None]+1)%80).sum(1)==1)
                tips=(times==(q[:,None]-1)%80).sum(1)==4
                n=np.bincount((q[majority|tips]-tips[majority|tips])%80)
                p,m=stats(n,g[:,0]);s=1 if p>0 else -1
                hi=[i for i in m if (-1)**i==s]
            z=row(a,v,r,top,g,s,ref,ref,t+37)
            print(json.dumps(dict(t=t,**z)),file=f,flush=True)
            print(t,round(z['distance_log100'],2),round(z['peak_log100'],2),sum(z['early']['leading'][i] for i in hi),len(hi),flush=True)
if __name__=='__main__':h4()
