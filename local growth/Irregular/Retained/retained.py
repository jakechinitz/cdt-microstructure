from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from lean import *
from budget import pipeline
import impulse
def outdir(tag):
    p=root/datetime.now().strftime(tag+'_%Y%m%d_%H%M%S_%f')
    p.mkdir();print(p.name,flush=True);return p
@njit
def refine(J,e,w,c,steps,bits,active,synchronous=True):
    N=len(J)
    V=np.zeros(N*2);sm=np.zeros((N,3))
    for i in range(N):
        for a in range(4):
            V[N+i]+=w[i,a];V[J[i,a]]+=w[i,a]
    for t in range(steps):
        gain=1. if t<2 else 1.66
        sm.fill(0.)
        start=active[:N].copy() if synchronous else active[:N]
        for i in range(N):
            x=N+i
            for a in range(4):
                if start[J[i,a]]:active[x]=True
            for d in range(3):
                if active[x]:
                    s=0.
                    for a in range(4):s+=w[i,a]*(c[J[i,a],d]+e[i,a,d])
                    z=c[x,d]+gain*(s/V[x]-c[x,d])
                    if bits:
                        assert abs(z)<4
                        z=round(z*bits)/bits
                    c[x,d]=z
                for a in range(4):
                    j=J[i,a];sm[j,d]+=w[i,a]*(c[x,d]-e[i,a,d])
                    if active[x]:active[j]=True
        for i in range(N):
            if active[i]:
                for d in range(3):
                    z=c[i,d]+gain*(sm[i,d]/V[i]-c[i,d])
                    if bits:
                        assert abs(z)<4
                        z=round(z*bits)/bits
                    c[i,d]=z
    return c

@njit
def classify(J,sub,parent,flags,m):
    # feature = kind and local exposure. All uniform links are pinned.
    keys=np.empty(J.shape,np.int32)
    for i in range(len(J)):
        u=parent[i]
        for k in range(4):
            j=J[i,k];v=parent[j];a=flags[u];b=flags[v]
            if not m[u] and not m[v]:idx=0
            elif u==v:
                if a==0:idx=0
                else:idx=a+6*(k!=0)
            elif not m[u]:idx=12+b
            elif not m[v]:idx=18+a
            elif a+b==0:idx=0
            else:idx=24+a+b+10*(k!=0)
            keys[i,k]=idx
    return keys
def features(m,j,sub,parent):
    flags=sum(np.roll(~m,d,i).astype(np.int32) for i in range(3) for d in (-1,1)).ravel()
    return classify(j,sub,parent,flags,m.ravel())

@njit
def sensitivity(r,w,keys,n):
    grad=np.zeros((45,3,3))
    for i in range(len(r)):
        for j in range(4):
            for s in range(3):
                for t in range(3):grad[keys[i,j],s,t]+=r[i,j,s]*r[i,j,t]*w[i,j]
    return grad*2/n**3

def training(n,seed):
    rng=np.random.default_rng(seed)
    for p in [.03,.13,.26,.4,.55,.69,.8,.9,.96]:
        yield rng.random((n,)*3)<p
    for p in [.02,.045,.08]:
        m=rng.random((n,)*3)<p
        for _ in range(3):
            m=np.logical_or.reduce([m]+[np.roll(m,d,i) for d in (-1,1) for i in range(3)])
            if not m.all():yield m
def examples(n,seeds):
    for seed in seeds:
        for m in training(n,seed):
            g=Mesh(m);J=g.links
            yield J,edges(np.vstack([g.x,g.y]),J,n,g.N,F),g.w,features(m,J,g.sub,g.parent),n
def objective(ex,par,steps):
    res=[];jac=[]
    for J,e,w0,keys,n in ex:
        w=w0*np.exp(par[keys])
        c=relax(J,e,w,steps)
        r=e+c[J]-c[len(J):,None,:]
        H=sensitivity(r,w,keys,n)
        res.extend((H.sum(0)-np.eye(3)).ravel())
        jac.append(H[1:].reshape(44,9).T)
    return np.array(res),np.vstack(jac)
def fit(n,seeds,iters=8):
    ex=list(examples(n,seeds))
    par=np.zeros(45)
    for l in range(iters):
        r,G=objective(ex,par,24)
        a=.0003
        dx=np.linalg.solve(G.T@G+np.eye(44)*a,-G.T@r-a*par[1:])
        print(l,round(np.linalg.norm(r)/np.sqrt(len(ex)),6),round(max(abs(r)),5),round(max(abs(dx)),4),flush=True)
        par[1:]=np.clip(par[1:]+dx/max(1,max(abs(dx))/.5),-1.25,1.2)
    return par
if __name__=='__main__':
    o=outdir('fit')
    p=fit(9,[906,907])
    print(np.round(p,3))
    save(o/'coeff.json',p.tolist())
    err=objective(examples(11,[908]),p,32)[0]
    print('separate static max',max(abs(err)));save(o/'errors.json',err.tolist())
