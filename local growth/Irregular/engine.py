from static_test import *
from numba import prange,set_num_threads
from types import SimpleNamespace
import gc
set_num_threads(3)
@njit(parallel=True,fastmath=True)
def gradients(adj,pos,x,n,ridge):
    # Accumulate the same displacement moments as the four-port recursive
    # algorithm, by enumerating paths locally. Also measure the geometry.
    count=len(adj);out=np.empty((count,2,3))
    for i in prange(count):
        Q=np.empty(161,np.int32);back=np.empty(161,np.int32)
        Q[0]=i;back[0]=-1;end=1
        for j in range(53):
            v=Q[j]
            for d in range(4):
                b=adj[v,d]
                if b!=back[j]:
                    back[end]=v;Q[end]=b;end+=1
        C=np.zeros((3,5))
        for s in range(1,161):
            y=Q[s]
            a=pos[y,0]-pos[i,0];b=pos[y,1]-pos[i,1];c=pos[y,2]-pos[i,2]
            a-=n*round(a/n);b-=n*round(b/n);c-=n*round(c/n)
            for j in range(3):
                r=a if j==0 else (b if j==1 else c)
                C[j,0]+=r*a;C[j,1]+=r*b;C[j,2]+=r*c
                C[j,3]+=r*(x[0,y]-x[0,i]);C[j,4]+=r*(x[1,y]-x[1,i])
        for j in range(3):C[j,j]+=ridge
        for j in range(3):
            z=1./C[j,j]
            for l in range(5):C[j,l]*=z
            for p in range(3):
                if p!=j:
                    f=C[p,j]
                    for l in range(5):C[p,l]-=C[j,l]*f
        for p in range(2):
            for j in range(3):out[i,p,j]=C[j,p+3]
    return out
def prepare(m,settings):
    g=Mesh(m)
    if g.n%2 or (m.any() and not m.all()):g.check()
    steps,loops,width=settings
    if m.all() or not m.any():
        w=g.w;c=np.zeros((2*g.N,3));D=np.eye(3)
    else:D,c,w=calc(g,steps,loops,width)
    pos=np.vstack([g.x,g.y])+c@np.linalg.inv(F.T)
    adj=np.vstack([g.back+g.N,g.links]).astype(np.int32)
    W=np.vstack([w.ravel()[g.rev],w])
    return SimpleNamespace(n=g.n,N=g.N,adj=adj,w=W,vol=g.vol,pos=pos,D=D,factor=4*(g.n/L)**2/g.vol,
                anchor=g.anchor,parent=g.parent,sub=g.sub,mask=m)
@njit(parallel=True,fastmath=True)
def advance(q,p,adj,W,factor,pre,drift,nextstep):
    for i in prange(len(q)):
        x=q[i]
        lap=0.
        for j in range(4):lap+=W[i,j]*(q[adj[i,j]]-x)
        p[i]+=lap*factor[i]*pre
    if nextstep:
        for i in prange(len(q)):
            q[i]+=p[i]*drift
@njit(parallel=True)
def shift(x,grad,oldpos,newpos,oldbase,oldmask,parent,sub,n,oldN,N):
    y=np.empty((2,N*2))
    for i in prange(N*2):
        j=i%N;pid=parent[j]
        u=oldbase[pid]+(sub[j] if oldmask[pid] else 0)+(i//N)*oldN
        for k in range(2):
            v=x[k,u]
            for a in range(3):
                b=newpos[i,a]-oldpos[u,a]
                v+=grad[u,k,a]*(b-n*round(b/n))
            y[k,i]=v
    return y
def test(n,seed,rule,settings=(12,2,2),axis=(1,0,0),ridge=.03,fast=False):
    start=time.perf_counter()
    data=json.loads((home/'gravity_20261226_120159_986117'/'metric.json').read_text())
    scale=lambda t:np.interp(t,np.arange(106)*.01,data['scales'])
    k=np.array(axis)*2*np.pi/n
    omega=np.linalg.norm(np.linalg.solve(F.T,k))*n/L
    f=1+0j;v=-1j*omega
    times=[0,.35,.53,.75,1.03,1.05]
    z=None;rows=[];peak=0;calls=0
    for i,m in enumerate([np.zeros((n,)*3,bool)]+list(fronts(n,seed,rule))):
        if z is not None:
            G=gradients(g.adj,g.pos,z,n,ridge)
            oldbase,oldpos,oldmask,oldN=g.anchor,g.pos,g.mask.ravel(),g.N
            del g;gc.collect()
        g=prepare(m,settings)
        target=np.exp(1j*(g.pos@k))
        if z is None:z=np.array([target.real,omega*target.imag])
        else:
            z=shift(z,G,oldpos,g.pos,oldbase,oldmask,g.parent,g.sub,n,oldN,g.N)
            del G,oldbase,oldpos
        q,p=z
        error=lambda:np.sqrt(2*g.vol@((q-(target*f).real)**2)/g.vol.sum())/abs(f)
        j0,j1=times[i:i+2]
        steps=int(np.ceil((j1-j0)*n/.045-1e-6))
        cfl=int(np.ceil((j1-j0)*np.sqrt(2*np.max(g.factor*g.w.sum(1)))/(1.96*scale(j0))))
        if fast:steps=max(cfl,int(np.ceil([83,89,101,113,10][i]*n/27)))
        calls+=steps+1
        h=(j1-j0)/steps
        a=scale(np.linspace(j0,j1,steps+1));mid=scale(np.linspace(j0+h/2,j1-h/2,steps))
        pre=error();peak=max(peak,pre)
        for j in range(steps+1):
            coeff=h*a[j]*(.5 if j in (0,steps) else 1)
            drift=h/mid[j]**3 if j<steps else 0.
            advance(q,p,g.adj,g.w,g.factor,coeff,drift,j<steps)
            v-=coeff*omega**2*f;f+=drift*v
            if j%20==0 or j==steps:peak=max(peak,error())
        r=dict(stage=i,split=m.sum(),D=np.linalg.eigvalsh(g.D).tolist(),error=error(),before=pre,steps=steps,cfl=cfl,
               zero=abs(g.vol@p)/g.vol.sum()/omega,seconds=time.perf_counter()-start)
        rows.append(r);print(i,'%.4g'%r['error'],'%.4g'%r['zero'],np.round(r['D'],3),'%.1fs'%r['seconds'],flush=True)
        if peak>10 or not np.isfinite(r['error']):break
    return dict(n=n,seed=seed,rule=rule,settings=settings,axis=axis,ridge=ridge,force_calls=calls,rows=rows,peak=peak)
if __name__=='__main__':
    out=result('trial')
    for i,arg in enumerate(sys.argv[1:]):
        n,seed,rule,steps,loops,width=arg.split(',')
        save(out/f'v{i}.json',test(int(n),int(seed),rule,tuple(map(int,[steps,loops,width]))))
