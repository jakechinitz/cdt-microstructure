import sys,numpy as np,time
from edge import *
from sym import classes,Sym
class Fast:
    def __init__(s,p,cl,c):
        s.p=p;s.cl=cl;s.c=c;s.n=np.bincount(cl);m=np.full(len(p.E),c);m[p.fi]=cl
        # keep only one copy of each kind of piece/loop (same classes and same fixed lengths)
        key=lambda I: np.concatenate([m[I],np.round(np.where(m[I]==c,p.base[I],p.T[I]),9)],1)
        u,f,k=np.unique(key(p.PA),axis=0,return_index=True,return_counts=True);s.A=p.PA[f];s.wA=k
        u,f,k=np.unique(key(p.tr),axis=0,return_index=True,return_counts=True);s.R=p.tr[f];s.wR=k
        s.mA=m[s.A];s.mR=m[s.R]
        s.used=np.unique(np.r_[s.A.ravel(),s.R.ravel()]);print(' different pieces',len(s.A),'loops',len(s.R))
    def L(s,y): return s.p.L(y[s.cl])
    def all(s,y,hess=True):
        l=s.L(y);v,g=pg(jnp.array(l[s.A]));a,h=tg(jnp.array(l[s.R]));G=np.zeros(s.c+1)
        np.add.at(G,s.mA,np.array(g)*s.wA[:,None]);np.add.at(G,s.mR,2*np.pi*np.array(h)*s.wR[:,None])
        S=float((v*s.wA).sum()+2*np.pi*(a*s.wR).sum())
        if not hess: return S,G[:-1]
        M=np.zeros((s.c+1,)*2);H=np.array(ph(jnp.array(l[s.A])))*s.wA[:,None,None];K=2*np.pi*np.array(th(jnp.array(l[s.R])))*s.wR[:,None,None]
        np.add.at(M,(s.mA[:,:,None],s.mA[:,None,:]),H);np.add.at(M,(s.mR[:,:,None],s.mR[:,None,:]),K)
        return S,G[:-1],M[:-1,:-1]
    def shape(s,y):
        l=s.L(y)
        if (l[s.used]<=0).any(): return -1.
        return np.linalg.eigvalsh(np.array(gv(jnp.array(l[s.A]))))[:,0].min()
def track(s,y,maxstep=1500,ds=.05,floor=1e-4,say=False):
    D=1/np.sqrt(s.n);S,g0,H=s.all(y);g0=g0*D;y=y/D   # scaled so every link counts the same
    tau=0.;prev=np.zeros(s.c+1);prev[-1]=1;folds=0;last=1
    f=lambda z:s.all(z*D);top=0
    for q in range(maxstep):
        S,g,H=f(y);J=np.c_[H*D[:,None]*D[None],g0]     # d/dtau of g-(1-tau)g0 = +g0
        U,w,V=np.linalg.svd(J,full_matrices=True);tan=V[-1];tan*=np.sign(tan@prev) or 1
        if np.sign(tan[-1])!=last: folds+=1;last=np.sign(tan[-1])
        while True:
            z=np.r_[y,tau]+ds*tan;good=False
            if tan[-1]>0 and z[-1]>1: z=np.r_[y,tau]+(1-tau)/tan[-1]*tan
            for k in range(6):
                if s.shape(z[:-1]*D)<=floor: break
                S,g,H=f(z[:-1]);r=g*D-(1-z[-1])*g0
                if np.linalg.norm(r)<1e-9: good=True;break
                J=np.r_[np.c_[H*D[:,None]*D[None],g0],[tan]];z=z-np.linalg.solve(J,np.r_[r,0])
            if good: break
            ds/=2
            if ds<1e-7: return y*D,tau,folds,q,'wall: a piece goes flat (%.5f)'%s.shape(y*D) if s.shape(y*D)<20*floor else 'stuck'
        prev=tan;y=z[:-1];tau=z[-1];top=max(top,tau);ds=min(ds*(1.5 if k<=2 else 1),.5)
        if say and q%50==0: print('    ',q,'dial %.4f folds %d shape %.4f reach %.2f'%(tau,folds,s.shape(y*D),(y*D).max()),flush=True)
        if abs(tau-1)<1e-12:
            return y*D,tau,folds,q,'ARRIVED'
        if (y*D).max()>60: return y*D,tau,folds,q,'runs off'
    return y*D,tau,folds,q,'step limit, best dial %.3f'%top
if __name__=='__main__':
    n,TM,tr=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]);p=Problem('low',n,TM,[(0,0,0,8)]);cl,c=classes(p,n);s=Fast(p,cl,c)
    x0,f=p.feasible(p.sp[p.fi]);y0=np.bincount(cl,x0)/s.n;t0=time.time()
    S,g,H=s.all(y0);S2,g2=p.grad(y0[cl]);print(' reduced = full:',abs(S-S2),abs(g-np.bincount(cl,g2)).max())
    rng=np.random.default_rng(5)
    for k in range(tr):
        y=y0.copy()
        if k:
            for a in (.3,.15,.08,.04):
                z=y0+rng.normal(size=c)*a
                if s.shape(z)>1e-3: y=z;break
        y,tau,fo,q,msg=track(s,y,say=(k==0));T=p.total(y[cl]);m=p.mins(y[cl]);S,g,H=s.all(y)
        print(' start',k,msg,'| dial %.5f folds %d steps %d | force %.1e | sum %.4f ln W %.4f/%.4f | shape %.4f, not real in real time %d  %.0fs'%(tau,fo,q,np.linalg.norm(g/np.sqrt(s.n)),T[0],.04593*T[0],.0768*T[0],m[0],m[4],time.time()-t0),flush=True)
        if msg=='ARRIVED': np.savez('stat_%d_%d.npz'%(n,k),y=y,cl=cl)
