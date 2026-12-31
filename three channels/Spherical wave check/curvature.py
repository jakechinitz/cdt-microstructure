"""Read-only directional observability of local magnetic Weyl curvature."""
from audit import *
from collections import Counter
from functools import lru_cache
pairs=list(itertools.combinations(range(3),2))
S=np.concatenate([Q,[np.eye(3)/np.sqrt(3)]])
anti=np.array([J[0,i,1:,1:] for i in range(3)])/np.sqrt(2)
def bilinear(x,A,y):
    return np.einsum('ei,kij,ej->ek',x,A,y)
def design(a,b):
    # Hodge dual of an oriented orthonormal tangent bivector. Overall sign irrelevant.
    e=np.cross(a[:,1:],b[:,1:])
    m=a[:,0,None]*b[:,1:]-b[:,0,None]*a[:,1:]
    assert max(abs(dot(e,e)+dot(m,m)-1))<1e-9 and max(abs(dot(e,m)))<1e-9
    return np.c_[bilinear(e,S,e),bilinear(m,S,m),2*bilinear(e,anti,m)],2*bilinear(e,Q,m)
def measure(a,b):
    N,H=design(a,b)
    P=H-N@np.linalg.lstsq(N,H,rcond=1e-10)[0]
    s=np.linalg.svd(P,compute_uv=False)
    k=int((s>1e-9).sum())
    err=None
    if k==5:
        read=np.linalg.pinv(P)
        err=max(abs(read@N).max(),abs(read@H-np.eye(5)).max(),abs(read@np.ones(len(P))).max())
        # Independent Riemann bilinear on the normal planes, arbitrary rotation of helicity pair
        E=np.cross(a[:,1:],b[:,1:])
        M=a[:,0,None]*b[:,1:]-b[:,0,None]*a[:,1:]
        plus=np.diag([1.,-1.,0.])
        cross=np.array([[0.,1.,0.],[1.,0.,0.],[0.,0.,0.]])
        # Rotation of a transverse metric strain by the curl with propagation along z
        for h in (plus,cross):
            B=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,0.]])@h
            test=2*dot(E@B,M)+dot(E@h,E)-dot(M@h,M)
            err=max(err,abs((read@test)@Q.reshape(5,9)-B.ravel()).max())
        assert err<1e-8
    return s,k,err
def pose(t):
    D=np.where(t[:,None]==t,1.,7.);np.fill_diagonal(D,0)
    K=-.5*(np.eye(5)-.2)@D@(np.eye(5)-.2)
    w,h=np.linalg.eigh(K)
    X=h[:,1:]*np.sqrt(w[1:])
    n=np.linalg.lstsq(X,t-t.mean(),rcond=None)[0]
    O=np.linalg.qr(n[:,None],mode='complete')[0]
    if n@O[:,0]<0:O[:,0]*=-1
    X=X@O
    assert np.allclose(((X[:,None]-X)**2).sum(2),D)
    return X
def unfold(x,p,d):
    # Solve distances to shared face then place on opposite side.
    A=x[1:]-x[0];n=np.linalg.svd(A)[2][-1]
    b=(d[0]-d[1:]+dot(A,A))/2
    y=np.linalg.lstsq(A,b,rcond=None)[0]
    z=x[0]+y-np.sign((p-x[0])@n)*np.sqrt(d[0]-y@y)*n
    assert np.allclose(dot(x-z,x-z),d)
    return z
@lru_cache(None)
def probe(nt,times,dup):
    t=(np.arange(5)>=nt).astype(int)
    X=pose(t)
    tris=[X[list(tr)] for tr in itertools.combinations(range(5),3)]
    for j,r in enumerate(times):
        f=[i for i in range(5) if i!=j]
        z=unfold(X[f],X[j],np.where(t[f]==r,1.,7.))
        for i,k in itertools.combinations(f,2):
            if any(dup[j]==dup[o] for o in range(5) if o not in (j,i,k)):continue
            tris.append(np.array([z,X[i],X[k]]))
    v=np.array(tris)
    a=unit(v[:,1]-v[:,0]);b=v[:,2]-v[:,0];b=unit(b-dot(a,b)[:,None]*a)
    R=np.linalg.qr(np.random.default_rng(341).normal(size=(3,3)))[0]
    U=la.block_diag(1.,R)
    out=[]
    for m in (10,len(a)):
        s,k,err=measure(a[:m],b[:m])
        rot=measure(a[:m]@U,b[:m]@U)[0]
        assert max(abs(rot-s))<1e-8
        out.append(dict(rank=k,rows=m,smin=s[-1],condition=float(s[0]/s[-1]) if k==5 else None,
                     good=bool(k==5 and s[0]<=10*s[-1]),err=err))
    return out
def summarize(vals):
    a={}
    for j,name in enumerate(('single','star')):
        x=[(v[j],w) for v,w in vals]
        n=sum(w for r,w in x)
        def quant(key):
            z=[np.repeat(r[key],w) for r,w in x if r[key]!=None]
            return np.percentile(np.concatenate(z),[0,50,100]) if z else None
        a[name]=dict(n=n,rank=[sum(w for r,w in x if r['rank']==k) for k in range(6)],
                     fraction=sum(w for r,w in x if r['good'])/n,
                     rows=quant('rows'),condition=quant('condition'),smin=quant('smin'),error=quant('err'))
    return a
def main():
    res=[]
    for sw in times:
        for idx,pid in enumerate(pids):
            guard.gate()
            meta=json.loads((here/f'transfer_{pid}_{sw}.json').read_bytes())
            f=root/f'block_{sw:08d}'/f'{idx}.npz'
            assert sha(f)==meta['source']
            with np.load(f) as z:
                p=z['p'];t=z['v'][:,1].copy()
            v=p[:,1:6];nbr=p[:,6:]
            tm=t[v];low=np.where(np.ptp(tm,1)>1,tm.max(1),tm.min(1))
            select=np.flatnonzero(np.isin(low,meta['layers'][:2]))
            angles=Counter()
            for i in select:
                c=v[i];l=low[i];bot=tm[i]==l
                k=int(bot.sum())
                order=np.argsort(~bot,kind='stable')
                apex=[]
                for j in order:
                    diff=set(v[nbr[i,j]]).difference(c)
                    assert len(diff)==1 and c[j] not in v[nbr[i,j]]
                    apex.append(diff.pop())
                dt=tuple(int(x) for x in (t[apex]-l+2)%40-2)
                d=tuple(apex.index(x) for x in apex)
                angles[k,dt,d]+=1
            vals={k:[] for k in range(1,5)}
            for key,count in angles.items():vals[key[0]].append((probe(*key),count))
            bytype={str(k):summarize(val) for k,val in vals.items() if val}
            allrows=summarize(sum(vals.values(),[]))
            res.append(dict(parent=pid,sweep=sw,source=meta['source'],all=allrows,bytype=bytype,
                patterns=[[list(k),n] for k,n in sorted(angles.items())]))
            print(pid,sw,allrows['single']['rank'],allrows['star']['rank'],allrows['star']['fraction'],allrows['star']['condition'],guard.mem(),flush=True)
    put(here/'curvature.json',res)
if __name__=='__main__':
    job=guard.limit()
    main()
