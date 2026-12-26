from signal_mesh import mesh,bfs
import numpy as np,csv,sys
from time import perf_counter
pi=np.pi
def unit(x):return x/np.linalg.norm(x,axis=1)[:,None]
def dist(x):return np.arccos(np.clip(x@x.T,-1,1))/pi
def probe(G,off,N,rng,L=48,H=28):
    # L training landmarks, H held-out sources and 1600 unseen targets
    n=len(G);samples=rng.choice(n,min(n,L+H+1600),replace=False)
    D,hist=bfs(G,samples[:L+H],samples)
    assert np.all(D[:,:L+H]==D[:,:L+H].T)
    h=hist/hist.sum()
    md=np.arange(len(h))@h
    u=np.minimum(1,(np.arange(len(h))+.5)/(2*md))
    F=u-np.sin(2*pi*u)/(2*pi)
    ks=np.max(abs(h.cumsum()-F))
    tr=D[:L,:L].mean()*L/(L-1)*2
    K=np.cos(pi*np.minimum(1,D[:L]/tr))
    ev,V=np.linalg.eigh(K[:,:L])
    Z=unit(K.T@(V[:,-4:]/np.sqrt(ev[-4:])))
    actual=D[L:,L+H:]
    scaled=actual/tr
    pred=np.arccos(np.clip(Z[L:L+H]@Z[L+H:].T,-1,1))/pi
    rmse=lambda x:np.sqrt(np.mean(x**2))
    fit=rmse(pred-scaled)
    if N is not None:
        z=N[np.searchsorted(off,samples,side='right')-1]
        angles=np.arccos(np.clip(z[L:L+H]@z[L+H:].T,-1,1))/pi
        ext=rmse(angles-actual/(2*md))
    else:ext=np.nan
    return [n,md,md/n**(1/3),ks,np.linalg.norm(ev[:-4])/np.linalg.norm(ev),fit,rmse(.5-scaled),ext,D[:,L+H:].mean(1).std()/md,actual.max()/(2*md)]
def periodic(m,seed):
    import spatial
    from zones import dirs
    from itertools import combinations
    tri=np.array(list(combinations(range(m),3)))
    x=dirs(m,seed)[tri]
    normals=unit(np.column_stack([(-1)**i*np.linalg.det(np.delete(x,i,axis=2)) for i in range(4)]))
    normals=np.vstack([normals,-normals])
    def callback(g,s,flag):
        if flag:
            result.extend(probe(g,np.arange(0,len(g)+1,48),normals,np.random.default_rng(15000+m*7+seed)))
        return 0.
    result=[];original=spatial.distances
    spatial.distances=callback
    try:spatial.build(m,seed,True)
    finally:spatial.distances=original
    return result
if __name__=='__main__':
    with open(sys.argv[1],'x',newline='') as f:
        w=csv.writer(f);w.writerow('kind m seed t phase n mean scaled ks residual holdout null angular source_cv far'.split())
        for m in (9,13,19,27,37):
            for seed in (31,32,33):
                for t in sorted(set(round(m*c-.5) for c in (.5,1/3,.25,1/6)),reverse=True):
                    G,off,N,_=mesh(m,seed,t)
                    r=probe(G,off,N,np.random.default_rng(seed*101+m*7+t),48,28)
                    w.writerow(['bit',m,seed,t,(t+.5)/m,*r]);f.flush()
                    if t==m//2:print('bit',m,seed,len(G),np.round(r[1:8],4),flush=True)
                    del G
            t=m//2
            G,off,N,_=mesh(m,31,t,True)
            r=probe(G,off,None,np.random.default_rng(m*7+t+5000))
            w.writerow(['ordered',m,31,t,.5,*r]);f.flush();del G
        for m in (8,12,18,26,36):
            for seed in (0,1,2):
                r=periodic(m,seed)
                w.writerow(['periodic',m,seed,-1,.5,*r]);f.flush()
                print('periodic',m,seed,np.round(r[1:8],4),flush=True)
