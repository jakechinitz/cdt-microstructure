import numpy as np
from room import sh,pos,d
c=1/3.;E=np.c_[c*np.ones(4),d];eta=np.diag([-1.,1,1,1]);g=E@eta@E.T;gi=np.linalg.inv(g)
print('g^ab same link %.1e, different links %.4f to %.4f'%(abs(np.diag(gi)).max(),gi[~np.eye(4,dtype=bool)].min(),gi[~np.eye(4,dtype=bool)].max()))
# (a) free waves: for each random wave solve the rule for the tick part, then count
rng=np.random.default_rng(0);cnt=[];res=[]
iu=[(a,b) for a in range(4) for b in range(a,4)]
for _ in range(200):
    ks=rng.normal(size=3);ks*=rng.uniform(.05,2.5)/np.linalg.norm(ks);ph=d@ks;z=np.exp(-1j*ph) # shift factor per link, times 1/lam per tick
    e1=z.sum();e2=(e1**2-(z**2).sum())/2;lam=np.roots([1,-e1/2,e2/6]);lam=lam[np.argmax(abs(lam))];Z=z/lam;D=1-Z;res.append(abs(D@gi@D)/abs(D@D.conj()))
    C=np.zeros((4,10),complex);R=np.zeros((10,4),complex)
    for q,(a,b) in enumerate(iu):
        C[b,q]+=D[a]
        if a!=b:C[a,q]+=D[b]
        up=gi@D
        for s in range(4):R[q,s]=up[a]*(b==s)+up[b]*(a==s)-gi[a,b]*D[s]
    r1=np.linalg.matrix_rank(C,1e-8*np.linalg.norm(C));ker=10-r1;rg=np.linalg.matrix_rank(R,1e-8*np.linalg.norm(R));inside=abs(C@R).max()/np.linalg.norm(C)/np.linalg.norm(R);cnt.append((ker-rg,inside))
cnt=np.array(cnt);print('(a) kinds of wave: %s for 200 waves; rule = metric operator to %.0e; relabelings stay inside to %.0e'%(sorted(set(cnt[:,0].astype(int))),max(res),cnt[:,1].max()))
def step(f1,f0):
    s1=[sh(f1,i) for i in range(4)];g0=[sh(f0,i) for i in range(4)];return .5*sum(s1)-sum(sh(g0[i],j) for i in range(4) for j in range(i))/6
def path(V,T,x0):   # links used by a stock with velocity V (steps a tick)
    u=.25+.75*(d@V);x=np.array(x0);L=[];acc=np.zeros(4)
    for t in range(T):
        acc+=u;a=int(np.argmax(acc));acc[a]-=1;L.append((x.copy(),a));x=x.copy();x[a]+=1
    return L,x,u
def field(segs,T,keep=False):  # segs: list of (start tick, links, u*mass*gamma). returns A[seg][a]
    A=[[np.zeros((T+2,)*3) for a in range(4)] for _ in segs];O=[[np.zeros((T+2,)*3) for a in range(4)] for _ in segs];hist=[]
    for q,(t0,L,p) in enumerate(segs):
        if t0==0:y=L[0][0];A[q][L[0][1]][y[0],y[1],y[2]]+=1.
    for t in range(T):
        for q,(t0,L,p) in enumerate(segs):
            for a in range(4):
                n=step(A[q][a],O[q][a]);k=t+1-t0
                if 0<=k<len(L) and L[k][1]==a:
                    y=L[k][0];n[y[0],y[1],y[2]]+=1.
                O[q][a],A[q][a]=A[q][a],n
        hist=[A,O]
    return hist
K=36. # 3 a tick of room for a unit at rest
# (b) break-up
T=36;L0,x,u0=path(np.zeros(3),12,[0]*4);n=np.array([1,.4,-.3]);n/=np.linalg.norm(n);V=.5*c*n;gm=1/np.sqrt(1-.25);L1,_,u1=path(V,T-11,x);L2,_,u2=path(-V,T-11,x);p0=2*gm*u0;p1,p2=gm*u1,gm*u2;print('    momentum before minus after %.0e'%abs(p0-p1-p2).max())
A,O=field([(0,L0,p0),(12,L1,p1),(12,L2,p2)],T);mx=0;big=0;X,m=pos(T+1,T)
g1=np.zeros((T+2,)*3);g0_=g1.copy();g1[0,0,0]=1.
for t in range(T):g1,g0_=step(g1,g0_),g1
for b in range(4):
    H=[sum(A[q][a]*p[b] for q,p in enumerate((p0,p1,p2))) for a in range(4)];Ho=[sum(O[q][a]*p[b] for q,p in enumerate((p0,p1,p2))) for a in range(4)]
    dv=sum(H[a]-sh(Ho[a],a) for a in range(4));big=max(big,max(abs(h[m]).max() for h in H));mx=max(mx,abs((dv-g1*p0[b])[m]).max())
print('(b) D_a H^ab at worst %.1e of H, everywhere, after the break-up'%(mx/big),flush=True)
# (c),(d)
T=118;X,m=pos(T+1,T);GM=2.205
for vv in(0.,.3,.6):
    V=vv*c*n;gm=1/np.sqrt(1-vv*vv);LL,xe,u=path(V,T+1,[0]*4);xe=LL[T][0];A,_=field([(0,LL,gm*u)],T);A=A[0];src=sum(xe[i]*d[i] for i in range(4));R=X-src;par=R@n;rr=np.sqrt((R**2).sum(-1)+(gm**2-1)*par**2);far=np.sqrt((X**2).sum(-1));U=np.r_[gm,gm*vv*n]
    H=np.zeros((4,4)+A[0].shape)
    for a in range(4):
        for b in range(4):H[a,b]=K*A[a]*gm*u[b]
    H=.5*(H+H.swapaxes(0,1));Hm=np.einsum('am,bn,abxyz->mnxyz',E,E,H);
    Ul=eta@U;tr=np.einsum('mn,mnxyz->xyz',eta,Hm);h=Hm-.5*eta[:,:,None,None,None]*tr
    for lo,hi in((6,9),(12,15),(15,18),(18,22)):
        z=m&(rr>=lo)&(rr<hi)&(far<.8*T*c)
        if z.sum()<20:continue
        clk=np.einsum('m,n,mnk->k',Ul,Ul,h[:,:,z])*rr[z]/(2*GM);sp=(tr[z]+0)*0
        P=eta+np.outer(Ul,Ul);space=np.einsum("mn,mnk->k",P,h[:,:,z])*rr[z]/(2*GM)/3
        s='v %.1f, %2d-%2d steps: clocks %.3f, space %.3f of 2GM/c2r'%(vv,lo,hi,clk.mean(),space.mean())
        if vv==0:
            lt=[]
            for q in rng.normal(size=(40,3)):
                l=np.r_[1,q/np.linalg.norm(q)];ll=eta@l;lt.append((np.einsum('m,n,mnk->k',ll,ll,h[:,:,z])*rr[z]).mean())
            s+=', light feels %.3f times the pull on slow stock'%(np.mean(lt)/(clk.mean()*2*GM))
        ex=np.einsum('m,n->mn',U,U)[:,:,None]*4*GM/rr[z];s+=' | all ten numbers against the law: off by %.1f%% on average'%(100*np.sqrt(((Hm[:,:,z].mean(2)-ex.mean(2))**2).sum()/(ex.mean(2)**2).sum()))+', place by place %.1f%%'%(100*np.sqrt(((Hm[:,:,z]-ex)**2).sum()/(ex**2).sum()))
        print(s,flush=True)
