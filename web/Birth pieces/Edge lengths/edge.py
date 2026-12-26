import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../..'))
import sys,itertools,collections,numpy as np,jax,jax.numpy as jnp,time
jax.config.update('jax_enable_x64',True)
import scipy.sparse as sps
sys.setrecursionlimit(100000)
n3=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
PR=[(i,k) for i in range(5) for k in range(i+1,5)];PQ={p:q for q,p in enumerate(PR)}
TRI=list(itertools.combinations(range(5),3));OPP=[[x for x in range(5) if x not in T] for T in TRI]
TE=np.array([[PQ[a,b],PQ[b,c],PQ[a,c]] for a,b,c in TRI])
def load(kind,n,TM,spots):
    if kind=='up':
        sys.path.insert(0,_R+'/web/Birth pieces')
        from closed import Web
        w=Web(n,TM)
        for c in spots:
            for j in range(4): assert w.birth(w.ids[c],j,'up')['fail']==0
        t=w.ticks();unit=collections.defaultdict(set)
        for v,f in w.P:
            for i in range(4):
                if t[v[i+1]]-t[v[i]]==1: unit[v[i]].add((v[i+1],f[i]))
        return w.P,t,unit
    sys.path.insert(0,_R+'/local growth/Native 3D/Fixed histories/Birth walls/Collisions')
    from direct import History
    w=History(n,TM,spots);t=w.ticks();unit=collections.defaultdict(set)
    for (a,i),b in w.arrows.items():
        if t[b]-t[a]==1: unit[a].add((b,i))
    return w.P,t,unit
def gram(L):
    g=[]
    for i in range(1,5):
        for k in range(1,5): g.append((L[PQ[0,i]]+L[PQ[0,k]]-(0. if i==k else L[PQ[min(i,k),max(i,k)]]))/2)
    return jnp.stack(g).reshape(4,4)
def area(a,b,c): return jnp.sqrt(2*(a*b+b*c+c*a)-a*a-b*b-c*c)/4
BM=jnp.concatenate([-jnp.ones((1,4)),jnp.eye(4)])
def piece(L): # - sum area x angle
    U=BM@jnp.linalg.inv(gram(L))@BM.T; s=0.
    for q,(i,k) in enumerate(OPP):
        s-=area(*(L[TE[q,z]] for z in range(3)))*jnp.arccos(-U[i,k]/jnp.sqrt(U[i,i]*U[k,k]))
    return s
pg=jax.jit(jax.vmap(jax.value_and_grad(piece)));ph=jax.jit(jax.vmap(jax.hessian(piece)))
ta=lambda s: area(s[0],s[1],s[2])
tg=jax.jit(jax.vmap(jax.value_and_grad(ta)));th=jax.jit(jax.vmap(jax.hessian(ta)));gv=jax.jit(jax.vmap(gram))
class Problem:
    def __init__(s,kind,n,TM,spots,freeall=None):
        P,t,unit=load(kind,n,TM,spots);s.P=P;s.t=t;s.TM=TM
        memo={}
        def disp(a,b):
            if a==b: return (0,0,0,0)
            if t[b]<=t[a]: return None
            if (a,b) in memo: return memo[a,b]
            r=None
            for x,f in unit[a]:
                d=disp(x,b)
                if d is not None: q=list(d);q[f]+=1;r=tuple(q);break
            memo[a,b]=r;return r
        V=np.array([v for v,f in P]);nv=V.max()+1
        ek=np.stack([V[:,i]*nv+V[:,k] for i,k in PR],1);ue,inv=np.unique(ek.ravel(),return_inverse=True);s.pi=inv.reshape(ek.shape)
        s.E=np.stack([ue//nv,ue%nv],1);tt=np.zeros(nv);
        for v,x in t.items(): tt[v]=x
        s.T=tt[s.E[:,1]]-tt[s.E[:,0]];s.t0=tt[s.E[:,0]];s.t1=tt[s.E[:,1]];s.tt=tt
        s.sp=np.zeros(len(s.E));free=np.zeros(len(s.E),bool)
        for q,(a,b) in enumerate(s.E):
            d=disp(a,b)
            if d is None: free[q]=True
            else: x=np.array(d)@n3;s.sp[q]=x@x
        # only the window clear of the cut-off end
        s.cut=TM-4
        steps=np.zeros(len(s.E));cnt=np.zeros(len(s.E))
        for q,(i,k) in enumerate(PR): np.add.at(steps,s.pi[:,q],k-i);np.add.at(cnt,s.pi[:,q],1)
        m=steps/cnt;s.sp[free]=(m*(4-m)/3)[free];s.free=free;s.setfree()
    def setfree(s):
        s.fi=np.nonzero(s.free)[0];s.pos=-np.ones(len(s.E),int);s.pos[s.fi]=np.arange(len(s.fi))
        act=s.free[s.pi].any(1);s.act=act;s.PA=s.pi[act]
        # triangles holding a free link
        V=np.array([v for v,f in s.P])[act];tr=s.PA[:,TE].reshape(-1,3)
        tr=np.unique(tr,axis=0);s.tr=tr[s.free[tr].any(1)]
        s.base=s.sp+s.T**2/9
    def L(s,x):
        l=s.base.copy();l[s.fi]=x+s.T[s.fi]**2/9;return l
    def mins(s,x):
        l=s.L(x);e=np.linalg.eigvalsh(np.array(gv(jnp.array(l[s.PA]))));lr=l-2*s.T**2/9;r=np.linalg.eigvalsh(np.array(gv(jnp.array(lr[s.PA]))))
        return e[:,0].min(),r[:,1].min(),r[:,0].max(),int((e[:,0]<=1e-9).sum()),int(((r[:,1]<=1e-9)|(r[:,0]>=-1e-9)).sum())
    def grad(s,x):
        l=s.L(x);v,g=pg(jnp.array(l[s.PA]));a,h=tg(jnp.array(l[s.tr]));G=np.zeros(len(s.E))
        np.add.at(G,s.PA,np.array(g));np.add.at(G,s.tr,2*np.pi*np.array(h));return float(v.sum())+2*np.pi*float(a.sum()),G[s.fi]
    def hess(s,x):
        l=s.L(x);H=np.array(ph(jnp.array(l[s.PA])));K=2*np.pi*np.array(th(jnp.array(l[s.tr])));M=np.zeros((len(s.fi),)*2)
        for idx,h,k in ((s.PA,H,10),(s.tr,K,3)):
            p=s.pos[idx]
            for a in range(k):
                for b in range(k):
                    ok=(p[:,a]>=0)&(p[:,b]>=0);np.add.at(M,(p[ok,a],p[ok,b]),h[ok,a,b])
        return (M+M.T)/2
    def total(s,x): # all inner loops
        l=s.L(x);A=l[s.pi];G=np.array(gv(jnp.array(A)));Bm=np.array(BM);U=Bm@np.linalg.inv(G)@Bm.T
        V=np.array([v for v,f in s.P]);nv=V.max()+1;S=0;k=[];w=[];ar=[]
        for q,(i,j) in enumerate(OPP):
            a,b,c=TRI[q];k.append((V[:,a]*nv+V[:,b])*nv+V[:,c]);w.append(np.arccos(np.clip(-U[:,i,j]/np.sqrt(U[:,i,i]*U[:,j,j]),-1,1)));x1,y1,z1=(A[:,TE[q,z]] for z in range(3));ar.append(np.sqrt(np.maximum(0,2*(x1*y1+y1*z1+z1*x1)-x1*x1-y1*y1-z1*z1))/4)
        u,f,inv=np.unique(np.concatenate(k),return_index=True,return_inverse=True);d=2*np.pi-np.bincount(inv,np.concatenate(w));ar=np.concatenate(ar)[f]
        lo=s.tt[u//nv//nv];hi=s.tt[u%nv];ok=(lo>=4)&(hi<=s.TM-5);bent=abs(d)>1e-7
        return float((ar*d)[ok].sum()),int((bent&ok).sum()),(lo[bent&ok].min() if (bent&ok).any() else None,hi[bent&ok].max() if (bent&ok).any() else None)
    def feasible(s,x,m=.03):
        from scipy.optimize import minimize
        T2=s.T**2/9;PJ=jnp.array(s.PA);b=jnp.array(s.sp);TT=jnp.array(T2);fi=jnp.array(s.fi)
        def loss(x):
            r=b.at[fi].set(x);a=jnp.linalg.eigvalsh(gv((r+TT)[PJ]));h=jnp.maximum(0,m-a[:,0]);c=jnp.linalg.eigvalsh(gv((r-TT)[PJ]))
            return jnp.sum(h**2)+jnp.sum(jnp.maximum(0,m-c[:,1])**2)
        f=jax.jit(jax.value_and_grad(loss));r=minimize(lambda z:tuple(np.asarray(q,float) for q in f(jnp.array(z))),x,jac=True,method='L-BFGS-B',options=dict(maxiter=3000,maxcor=30));return r.x,r.fun
def newton(p,x,it=60,verbose=True,floor=1e-4):
    mu=1e-2;S,g=p.grad(x);t0=time.time()
    for q in range(it):
        H=p.hess(x);w,Q=np.linalg.eigh(H);c=Q.T@g;ok=False
        for tr in range(14):
            dx=-Q@(w/(w*w+mu)*c);l=p.L(x+dx)
            e=np.linalg.eigvalsh(np.array(gv(jnp.array(l[p.PA]))))[:,0].min() if (l>0).all() else -1
            if e>floor:
                S2,g2=p.grad(x+dx)
                if np.linalg.norm(g2)<np.linalg.norm(g): ok=True;break
            mu=max(mu*6,1e-9)
        if not ok: break
        x=x+dx;S,g=S2,g2;mu*=.1
        if verbose and q%4==0: print('   step %d size of force %.3e smallest shape %.4f  soft directions %d  %.0fs'%(q,np.linalg.norm(g),e,(abs(w)<1e-4).sum(),time.time()-t0),flush=True)
        if np.linalg.norm(g)<1e-10: break
    return x,np.linalg.norm(g),w,H
if __name__=='__main__':
    kind,n,TM=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]);p=Problem(kind,n,TM,[(0,0,0,8)])
    late=(p.t0[p.fi]>TM-8).sum()
    print(kind,'box',n,'| free links',len(p.fi),'(near the cut-off end',late,') ticks',p.t0[p.fi].min(),p.t1[p.fi].max(),'| pieces touching',len(p.PA),'of',len(p.pi),flush=True)
    x,f=p.feasible(p.sp[p.fi]);print(' real example: left',f,'| mins',p.mins(x),'| sum area x angle, bent, ticks',p.total(x),flush=True)
    # check the force by differences
    rng=np.random.default_rng(0);d=rng.normal(size=len(x));d/=np.linalg.norm(d);h=1e-5
    print(' force check',(p.grad(x+h*d)[0]-p.grad(x-h*d)[0])/(2*h),p.grad(x)[1]@d,' curvature check',np.linalg.norm((p.grad(x+h*d)[1]-p.grad(x-h*d)[1])/(2*h)-p.hess(x)@d))
    y,g,w,H=newton(p,x);S=p.total(y)
    print(' END force %.2e | sum %.4f ln W %.4f / %.4f | bent %s | mins'%(g,S[0],.04593*S[0],.0768*S[0],S[1:]),p.mins(y),'| curvature signs + %d - %d, softest %.2e'%((w>0).sum(),(w<0).sum(),abs(w).min()))
    np.savez('sol_%s_%d.npz'%(kind,n),x=y,w=w)
