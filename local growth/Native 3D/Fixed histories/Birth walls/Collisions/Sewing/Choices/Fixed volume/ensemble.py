"""Exact discrete enumeration in shared physical-volume windows.
Only the plotted point profiles and their variances use independent samples.
"""
from library import *
from itertools import combinations_with_replacement,product
from functools import lru_cache
from scipy.special import gammaln,logsumexp
import csv
widths=(4,5,6)
# Walks on three widths. Edge 0=45, 1=56, 2=46.
edge={(0,1):0,(1,2):1,(0,2):2}
@lru_cache(None)
def routes(k):
    groups={}
    for p in product((1,2),repeat=k):
        n=0;v=[0];types=[];c=[0]*3
        for s in p:
            j=(n+s)%3
            z=edge[min(n,j),max(n,j)]
            types.append(z);c[z]+=1
            v.append(j);n=j
        if n==0:groups.setdefault(tuple(c),[]).append((tuple(v),tuple(types)))
    return groups
@lru_cache(None)
def events(d):
    M=np.zeros((math.comb(7+d,d),8),dtype=np.int16)
    for i,b in enumerate(combinations_with_replacement(range(8),d)):
        for j in b:M[i,j]+=1
    return M
def dwell(N,vis):
    # Group by total time on 4, 5 and 6. Independent placement into each visit.
    if vis[1] and vis[2]:
        u,v=np.triu_indices(N+1)
        W=np.stack([u,v-u,N-v],axis=1)
    elif vis[1] or vis[2]:
        W=np.zeros((N+1,3),int);W[:,0]=np.arange(N+1)
        W[:,1 if vis[1] else 2]=N-W[:,0]
    else:W=np.array([[N,0,0]])
    log=np.zeros(len(W))
    for i,m in enumerate(vis):
        if m:log+=gammaln(W[:,i]+m)-gammaln(W[:,i]+1)-gammaln(m)
    V=W@np.array([64,125,216])
    idx=V.argsort()
    return W[idx],V[idx],log[idx]
def tables(R,j):
    return [np.array([r['rules'][j]['V'] for r in R]),np.array([r['rules'][j]['A'] for r in R]),np.array([r['logcount'] for r in R])]
def bins(R,j,D,target,window):
    # Return 13 integer counts and the exact log-multiplicity for each feasible class.
    L=R[0]['L'];V,A,C=tables(R,j)
    lo=target*(1-window);hi=target*(1+window)
    for k in range(D//L+1):
        for (a,b,d),walks in routes(k).items():
            vis=[1+(a+d)//2,(a+b)//2,(b+d)//2]
            W,U,log=dwell(D-L*k,vis)
            M=events(d)
            B=a*V[0]+b*V[1]+M@V[2:]
            start=np.searchsorted(U,lo-B-1e-8);end=np.searchsorted(U,hi-B+1e-8,side='right')
            n=end-start
            if n.sum()==0:continue
            # Expand only combinations landing in the requested volume band.
            ix=np.repeat(np.arange(len(n)),n)
            iy=np.arange(len(ix))+(start-n.cumsum()+n)[ix]
            rows=np.empty((len(ix),13),np.int16)
            rows[:,:3]=W[iy];rows[:,3]=a;rows[:,4]=b;rows[:,5:]=M[ix]
            ways=log[iy]+math.log(len(walks))+math.lgamma(d+1)-gammaln(M[ix]+1.).sum(1)
            yield rows,ways
def info(R,j,D,mean,window):
    B=list(bins(R,j,D,mean*D,window))
    if not B:return
    X=np.vstack([z[0] for z in B]);M=np.concatenate([z[1] for z in B]);del B
    V,A,C=tables(R,j)
    T=X[:,3:]
    volume=X[:,:3]@[64,125,216]+T@V
    assert np.max(abs(volume-D*mean))<=window*D*mean+1e-7
    return X,M+T@C,T@A,volume
def measure(T,j,D,mean,w,policy,mode):
    X,logC,S,V=T
    yes=abs(V/(mean*D)-1)<=w+1e-12
    if policy=='distinct':yes&=X[:,5]==0
    r=dict(rule=['4/3','3/4'][j],layers=D,target=mean,half_pct=w*100,pile=policy,mode=mode,classes=int(yes.sum()))
    if not yes.any():return r,None
    idx=np.flatnonzero(yes)
    log=logC[idx]+(S[idx] if mode=='action' else 0.)
    p=np.exp(log-logsumexp(log))
    Z=X[idx]
    d=Z[:,5:].sum(1);k=Z[:,3]+Z[:,4]+d
    episodes=(Z[:,3]+d)//2
    def m(a):return float(p@a)
    r.update(mean_V4=m(V[idx]),mean_layers_change=m(k),episodes=m(episodes),one_excursion=m(episodes==1),
             reach6=m((Z[:,4]+d)>0),any_repeat=m(Z[:,5]>0),double_transitions=m(d),
             high_wait=m(Z[:,2]),wait5=m(Z[:,1]),wait4=m(Z[:,0]),largest_class=float(p.max()),
             relative_V4_error=m(abs(V[idx]/(mean*D)-1)),logZ=float(logsumexp(log)))
    return r,(idx,p)
def slices(R,j):
    P=[]
    for a in R:
        f=np.array(a['rules'][j]['profile'])
        # A block crossing a clock boundary contributes the final 1/48
        # of its regular volume density one sample into the adjacent block.
        f[1]+=a['n']**3/48;f[-2]+=a['m']**3/48
        assert np.max(abs(f[:3]-a['n']**3))<1e-7 and np.max(abs(f[-3:]-a['m']**3))<1e-7
        P.append(f)
    return P
def series(rng,z,P):
    a,b=z[3:5];d=z[5:].sum()
    paths=routes(a+b+d)[a,b,d]
    route,kinds=paths[rng.integers(len(paths))]
    direct=np.repeat(np.arange(2,10),z[5:])
    rng.shuffle(direct)
    waits=np.zeros(len(route),int)
    for v in range(3):
        points=np.flatnonzero(np.array(route)==v)
        m=len(points)
        if not m:continue
        k=z[v]
        bars=np.sort(rng.choice(k+m-1,m-1,replace=False))
        waits[points]=np.diff(np.r_[-1,bars,k+m-1])-1
    l=[64.];u=0
    for i,v in enumerate(route):
        l.extend([float(widths[v]**3)]*waits[i])
        if i==len(kinds):break
        e=kinds[i]
        if e==2:e=direct[u];u+=1
        f=P[e] if route[i+1]>v else P[e][::-1]
        assert abs(f[0]-l[-1])<1e-6
        l.extend(f[1:])
    return l
def sample(X,prob,P,D,seed,N=4096):
    rng=np.random.default_rng(seed)
    idx,p=prob
    cases=rng.choice(idx,N,p=p)
    prof=np.array([series(rng,X[k],P) for k in cases])
    assert prof.shape==(N,D+1)
    assert np.allclose(prof[:,[0,-1]],64)
    peak=prof.max(axis=1)
    # Fraction of sampled time points over halfway between the regular extremes.
    return prof.mean(axis=0),prof.std(axis=0),dict(peak=peak.mean(),peak_sd=peak.std(),time_above_140=(prof>140.).mean(),rms_fluct=np.sqrt(prof.var(0).mean()),samples=N)
def csvout(f,rows):
    with f.open('x',newline='') as h:
        sw=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        sw.writeheader();sw.writerows(rows)
def scan(R,out,Ds,means):
    out.mkdir()
    logs=[];profiles={}
    for D in Ds:
        for mean in means:
            for j in (0,1):
                T=info(R,j,D,mean,.005)
                if T is None:continue
                print('rows',D,mean,j,len(T[0]),flush=True)
                for w,policy,mode in product([.0001,.001,.005],['both','distinct'],['count','action']):
                    r,prob=measure(T,j,D,mean,w,policy,mode)
                    if prob is not None and w==.001 and mean==125:
                        key=f'd{D}_{j}_{policy}_{mode}'
                        avg,std,x=sample(T[0],prob,slices(R,j),D,397+len(logs))
                        profiles[key]=np.array([avg,std]);r.update(x)
                        print(key,r['classes'],*(round(float(r[k]),3) for k in ('episodes','reach6','any_repeat','rms_fluct')),flush=True)
                    logs.append(r)
                del T;gc.collect()
    np.savez_compressed(out/'profiles.npz',**profiles)
    csvout(out/'counts.csv',logs)
if __name__=='__main__':
    scan(load(),root/datetime.now().strftime('windows_%Y%m%d_%H%M%S'),[136,204,272],[125,100,150])
