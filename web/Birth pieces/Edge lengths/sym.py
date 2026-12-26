import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../..'))
import sys,itertools,collections,numpy as np,time
from edge import *
def classes(p,n,anchor=(0,0,0,8)):
    # symmetry of one birth: any swap of the four families
    sys.path.insert(0,_R+'/local growth/Native 3D/Fixed histories/Birth walls/Collisions')
    from direct import History
    w=History(n,p.TM,[anchor])
    assert [v for v,f in w.P][:50]==[v for v,f in p.P][:50]
    t0=anchor[3];a4=np.array(list(anchor[:3])+[t0-sum(anchor[:3])])
    maps=[]
    for s in itertools.permutations(range(4)):
        m={}
        for (x,r),i in w.ids.items():
            X=np.array(list(x[:3])+[x[3]-sum(x[:3])])-a4
            Y=[0]*4;R=[0]*4
            for k in range(4): Y[s[k]]=int(X[k]);R[s[k]]=r[k]
            Y=[Y[k]+int(a4[k]) for k in range(4)]
            m[i]=w.ids.get(((Y[0]%n,Y[1]%n,Y[2]%n,x[3]),tuple(R)))
        maps.append(m)
    idx={(a,b):q for q,(a,b) in enumerate(map(tuple,p.E))};lab=-np.ones(len(p.E),int);c=0
    for q in p.fi:
        if lab[q]>=0: continue
        a,b=p.E[q]
        for m in maps:
            u=idx.get((m[a],m[b]))
            assert u is not None and p.free[u],(q,)
            lab[u]=c
        c+=1
    return lab[p.fi],c
class Sym:
    def __init__(s,p,cl,c): s.p=p;s.cl=cl;s.c=c;s.n=np.bincount(cl)
    def grad(s,y): S,g=s.p.grad(y[s.cl]);return S,np.bincount(s.cl,g,s.c)
    def hess(s,y):
        H=s.p.hess(y[s.cl]);M=np.zeros((s.c,len(s.cl)));np.add.at(M,s.cl,H);K=np.zeros((s.c,s.c));np.add.at(K.T,s.cl,M.T);return K
    def ok(s,y,floor):
        l=s.p.L(y[s.cl]); return (l>0).all() and np.linalg.eigvalsh(np.array(gv(jnp.array(l[s.p.PA]))))[:,0].min()>floor
def solve(s,y,it=200,floor=1e-5,verbose=False):
    mu=1e-2;S,g=s.grad(y);D=np.sqrt(s.n)
    for q in range(it):
        H=s.hess(y)/D[:,None]/D[None];w,Q=np.linalg.eigh(H);c=Q.T@(g/D);good=False
        for tr in range(16):
            dy=-(Q@(w/(w*w+mu)*c))/D
            if s.ok(y+dy,floor):
                S2,g2=s.grad(y+dy)
                if np.linalg.norm(g2/D)<np.linalg.norm(g/D): good=True;break
            mu=max(mu*5,1e-12)
        if not good: break
        y=y+dy;S,g=S2,g2;mu*=.1
        if np.linalg.norm(g/D)<1e-11: break
        if verbose and q%20==0: print('  ',q,np.linalg.norm(g/D),flush=True)
    return y,np.linalg.norm(g/D),w,q
if __name__=='__main__':
    n=int(sys.argv[1]);TM=int(sys.argv[2]);p=Problem('low',n,TM,[(0,0,0,8)]);cl,c=classes(p,n);s=Sym(p,cl,c)
    print('box',n,'free links',len(cl),'kinds after symmetry',c)
    x0,f=p.feasible(p.sp[p.fi]);y0=np.bincount(cl,x0)/s.n;print(' symmetric real example ok:',s.ok(y0,1e-6))
    rng=np.random.default_rng(1);t0=time.time()
    for trial in range(int(sys.argv[3])):
        y=y0.copy()
        if trial:
            for a in (.5,.25,.1,.05):
                z=y0+rng.normal(size=c)*a
                if s.ok(z,1e-4): y=z;break
        y,g,w,it=solve(s,y);T=p.total(y[cl]);m=p.mins(y[cl])
        print(' start %d: force %.1e after %d | sum %.4f ln W %.4f | smallest shape %.5f real-time bad %d | longest space part %.2f | signs +%d -%d softest %.1e  %.0fs'%(trial,g,it,T[0],.04593*T[0],m[0],m[4],y.max(),(w>0).sum(),(w<0).sum(),abs(w).min(),time.time()-t0),flush=True)
        if trial==0: np.savez('sym_%d.npz'%n,y=y,cl=cl)
