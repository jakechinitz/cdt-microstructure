"""Two flat caps and a sum over durations. Symmetric local proposals and reversible length changes."""
import numpy as np,csv,sys
from numba import njit
from pathlib import Path
from zones import dirs
from time import perf_counter
def data(seed,scale=1):
    z=np.load(f'joint_{seed}.npz');v=z['v']
    u=dirs(4,seed);volume=abs(np.linalg.det(u))
    capB=np.sqrt(1-(u@u.T)[np.triu_indices(4,1)]**2).sum()/2 # B4 / 4pi per cap
    F=-np.log(np.maximum(1.e-9,scale*np.gradient(np.sqrt(v))))
    return v,z['B']/1.995,F,volume,capB
def kernel(G,F):
    norm=np.full_like(G,-np.inf)
    probs=np.zeros((*G.shape,17))
    for i,j in zip(*np.where(np.isfinite(G))):
        a=np.arange(max(4,i-8),min(i+9,len(F)))
        log=G[i,j]-G[i,a]-G[a,j]-F[a]
        norm[i,j]=np.logaddexp.reduce(log)
        probs[i,j,a-i+8]=np.exp(log-norm[i,j])
    return norm,probs.cumsum(2)
@njit
def calc(x,n,G,F,V,cap,M,s):
    e=F[4];v=2*cap
    assert x[0]==4 and x[n-1]==4
    for i in range(1,n):
        a=x[i-1];b=x[i];v+=.5*(V[a]+V[b])
        e+=G[a,b]+F[b]
    return e+.5*((v-M)/s)**2,v
@njit
def run(start,G,F,V,cap,N,P,M,s,steps,burn,stride,attempts,maxn,seed):
    np.random.seed(seed);n=len(start)
    x=np.empty(maxn,np.int32);x[:n]=start
    e,v=calc(x,n,G,F,V,cap,M,s);assert np.isfinite(e)
    out=np.zeros(((steps-burn)//stride,maxn),np.int16)
    traces=np.zeros((len(out),4));drift=0.;hits=0
    for it in range(steps):
        for _ in range(attempts):
            z=np.random.rand()
            if z<.4:
                if z<.2: # insert after index i
                    if n>=maxn:hits+=1;continue
                    i=np.random.randint(n-1)
                    a=x[i];b=x[i+1];q=np.random.rand();h=0
                    while h<17 and P[a,b,h]<=q:h+=1
                    if h==17:continue
                    c=a+h-8
                    dv=V[c]
                    budget=dv*(v-M+.5*dv)/s**2
                    if np.log(np.random.rand())<N[a,b]-budget:
                        e+=G[a,c]+G[c,b]+F[c]-G[a,b]+budget
                        v+=dv
                        for j in range(n,i+1,-1):x[j]=x[j-1]
                        x[i+1]=c;n+=1
                elif n>2:
                    i=np.random.randint(1,n-1)
                    a=x[i-1];c=x[i];b=x[i+1]
                    if not np.isfinite(G[a,b]):continue
                    dv=-V[c]
                    budget=dv*(v-M+.5*dv)/s**2
                    if np.log(np.random.rand())<-N[a,b]-budget:
                        e+=G[a,b]-G[a,c]-G[c,b]-F[c]+budget
                        v+=dv
                        for j in range(i,n-1):x[j]=x[j+1]
                        n-=1
                continue
            if n<=2:continue
            length=1 if z<.7 else np.random.randint(1,min(n-1,2<<np.random.randint(1,int(np.log2(n))+1)))
            i=np.random.randint(1,n-length);j=i+length
            if length>1 and np.random.rand()<.2:
                de=G[x[i-1],x[j-1]]+G[x[i],x[j]]-G[x[i-1],x[i]]-G[x[j-1],x[j]]
                if de<=0 or np.random.rand()<np.exp(-de):
                    for l in range(length//2):
                        a=i+l;b=j-1-l
                        x[a],x[b]=x[b],x[a]
                    e+=de
                continue
            step=1 if np.random.rand()<.5 else -1
            if length==1 and np.random.rand()<.25:step*=np.random.randint(2,5)
            de=0.;dv=0.;ok=True
            for l in range(i,j):
                a=x[l];b=a+step
                if b<4 or b>=len(V):ok=False;break
                c=x[l-1];d=c+step if l>i else c
                de+=G[d,b]-G[c,a]+F[b]-F[a]
                dv+=V[b]-V[a]
            if not ok:continue
            de+=G[x[j-1]+step,x[j]]-G[x[j-1],x[j]]
            de+=dv*(v-M+.5*dv)/s**2
            if de<=0 or np.random.rand()<np.exp(-de):
                for l in range(i,j):x[l]+=step
                e+=de;v+=dv
        if it%stride==0:
            ec,vc=calc(x,n,G,F,V,cap,M,s)
            drift=max(drift,abs(e-ec),abs(v-vc))
            assert np.isfinite(ec)
            v=vc;e=ec
            if it>=burn:
                l=(it-burn)//stride
                out[l,:n]=x[:n];traces[l,:]=np.array([float(n),e,v,float(hits)])
    return out,traces,drift
def initial(M,V,G,cap,kind):
    slope=(2.,4.,3.)[kind];count=(1,1,2)[kind]
    best=None;diff=np.inf
    for width in range(3,500):
        T=width*count
        t=np.arange(T+1)%width
        x=4+np.rint(slope*np.minimum(t,width-t)).astype(int)
        if x.max()>=len(V):break
        if not np.all(np.isfinite(G[x[:-1],x[1:]])):continue
        val=V[x[:-1]].sum()+2*cap
        if abs(val-M)<diff:best=x;diff=abs(val-M)
        if val>1.5*M:break
    assert best is not None
    return best
def test(seed,L,folder='caps',steps=24000,burn=10000,scale=1,sigma=.003):
    root=Path(folder);root.mkdir(exist_ok=True)
    V,G,F,cap,B=data(seed,scale)
    N,P=kernel(G,F)
    M=4/3*L**4*np.sqrt(9/(24*np.pi))
    for kind in range(3):
        save=root/f'c{seed}_{L}_{kind}.npz'
        if save.exists():continue
        x=initial(M,V,G,cap,kind)
        t=perf_counter()
        z,tr,dr=run(x,G,F,V,cap,N,P,M,sigma*M,steps,burn,20,4*L,8*L+100,2313+seed*800+L*3+kind)
        assert dr<.001 and tr[:,3].max()==0
        print(save,len(x),np.round(tr.mean(0)[:2],2),round(tr[:,2].mean()/M,4),z.max(),round(perf_counter()-t,1),flush=True)
        np.savez_compressed(open(save,'xb'),m=z,tr=tr,start=x,config=[M,scale,steps,burn,dr,cap,B,sigma])
if __name__=='__main__':
    for L in map(int,sys.argv[2:]):test(int(sys.argv[1]),L)
