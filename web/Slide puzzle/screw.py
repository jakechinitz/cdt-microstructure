import sys;from lib import *
from ortools.sat.python import cp_model
r=float(sys.argv[1]);mode=sys.argv[2] if len(sys.argv)>2 else 'both';seed=int(sys.argv[3]) if len(sys.argv)>3 else 0;amp=float(sys.argv[4]) if len(sys.argv)>4 else 0.
Lk=Links(lambda v,k:(0,1,0,0) if k==0 and v[0]==0 and v[2]>=0 else None)
# helper shift per class (v0,v2), least squares on the links, far classes held at the angle field
Q=np.linalg.svd(E[[1,3]])[2][2:];c=Q@E[2];c/=np.linalg.norm(c);d=np.array([-c[1],c[0]]);d*=np.sign(d@(Q@E[0]));cen=np.array([.5,0,-.5,0])
def field(a,b):
    y=Q@((np.array([a,0,b,0])-cen)@E);th=np.mod(np.arctan2(y@d,y@c),2*np.pi);return -(.5-th/2/np.pi)*E[1]
W=9;cl=[(a,b) for a in range(-W,W+1) for b in range(-W,W+1)];ix={q:i for i,q in enumerate(cl)};F=np.array([field(*q) for q in cl]);hold=np.array([max(abs(a-.5),abs(b+.5))>W-1.6 for a,b in cl])
rows=[];rhs=[]
for (a,b) in cl:
    for k in range(4):
        w=Lk.nx((a,0,b,0),k);q=(w[0],w[2])
        if q in ix and q!=(a,b): z=np.zeros(len(cl));z[ix[q]]+=1;z[ix[a,b]]-=1;rows.append(z);rhs.append(E[k]-np.array(w)@E+np.array((a,0,b,0))@E)
A=np.array(rows);B=np.array(rhs);fr=~hold;S=F.copy();S[fr]=np.linalg.lstsq(A[:,fr],B-A[:,hold]@F[hold],rcond=None)[0]
if amp: S=S+np.random.default_rng(seed).normal(size=S.shape)*amp*np.array([max(abs(a-.5),abs(b+.5))<2 for a,b in cl])[:,None]
pos=lambda v:np.array(v)@E+S[ix[v[0],v[2]]]
rho=lambda P:np.linalg.norm((P-cen@E)@Q.T,axis=-1)
pts=[v for v in itertools.product(range(-6,7),repeat=4) if np.linalg.norm((np.array(v)-cen)@E)<5.];P=np.array([pos(v) for v in pts]);T=Delaunay(P).simplices
def canon(vs):
    vs=sorted(vs);a=min(v[1] for v in vs);b=min(v[3] for v in vs);return tuple((v[0],v[1]-a,v[2],v[3]-b) for v in vs)
T=T[(np.linalg.norm(P[T]-cen@E,axis=2)<3.9).all(1)];web={canon([pts[i] for i in t]) for t in T}
web={s for s in web if rho(np.mean([pos(v) for v in s],0))<r+.8}
reg=[s for s in web if rho(np.mean([pos(v) for v in s],0))<r]
def orient(s): p=np.array([pos(v) for v in s]);return np.linalg.det(p[1:]-p[0])
cache={}
def sp(a,b):
    k=canon([a,b])
    if k not in cache: cache[k]=Lk.sp(*k)
    return cache[k]
def isok(ss):
    D=np.zeros((len(ss),5,5))
    for n,s in enumerate(ss):
        for i in range(5):
            for j in range(i+1,5): D[n,i,j]=D[n,j,i]=sp(s[i],s[j])
    nn=np.isnan(D).any((1,2));D=np.nan_to_num(D);x,y=eigs(D,np.array([[sum(v) for v in s] for s in ss],float));im=(x[:,0]>1e-3)&~nn;re=(y[:,0]<-1e-3)&(y[:,1]>1e-3)&~nn;return im,re
im,re=isok(reg);im2,re2=isok(list(web));print('r %.1f | region %d pieces per repeat, impossible now: imaginary %d real %d (whole neighbourhood %d, %d)'%(r,len(reg),(~im).sum(),(~re).sum(),(~im2).sum(),(~re2).sum()),flush=True)
def walls(s):
    o=np.sign(orient(s));return [(canon(s[:i]+s[i+1:]),int(o*(-1)**i)) for i in range(5)]
bd=collections.Counter()
for s in reg:
    for w,g in walls(s): bd[w]+=g
# candidates
verts=sorted({(v[0],v[2]) for s in reg for v in s});allv=[(a,x,b,y) for a,b in verts for x in range(-4,5) for y in range(-4,5)]
cand=set();DM=2.45
for (a,b) in verts:
    o=(a,0,b,0);p0=pos(o);N=[v for v in allv if v>o and np.linalg.norm(pos(v)-p0)<DM and not np.isnan(sp(o,v)) and sp(o,v)<3.7];PN=np.array([pos(v) for v in N]);ad=np.linalg.norm(PN[:,None]-PN[None],axis=2)<DM
    for i,j in itertools.combinations(range(len(N)),2):
        if ad[i,j]:
            C=[k for k in range(j+1,len(N)) if ad[i,k] and ad[j,k]]
            for k,l in itertools.combinations(C,2):
                if ad[k,l]: cand.add(canon((o,N[i],N[j],N[k],N[l])))
cand=list(cand);PP=np.array([[pos(v) for v in s] for s in cand]);vol=np.linalg.det(PP[:,1:]-PP[:,:1]);keep=(abs(vol)>.03)&(rho(PP.mean(1))<r+.3);cand=[s for s,k in zip(cand,keep) if k]
im,re=isok(cand);ok=im&re if mode=='both' else re if mode=='real' else im;good=[s for s,k in zip(cand,ok) if k];print('candidates %d, possible %d  %.0fs'%(len(cand),len(good),time.time()-t0),flush=True)
M=cp_model.CpModel();x=[M.NewBoolVar('') for _ in good];side=collections.defaultdict(list)
for i,s in enumerate(good):
    for w,g in walls(s): side[w].append((i,g))
feas=True
for w in set(side)|{w for w in bd if bd[w]}:
    l=side.get(w,[]);
    if not l: feas=False;continue
    M.Add(sum(g*x[i] for i,g in l)==bd.get(w,0))
    for sg in (1,-1):
        q=[x[i] for i,g in l if g==sg]
        if len(q)>1: M.AddAtMostOne(q)
out={canon([a,b]) for s in web if s not in set(reg) for a,b in itertools.combinations(s,2)};edg=collections.defaultdict(list)
for i,s in enumerate(good):
    for a,b in itertools.combinations(s,2): edg[canon([a,b])].append(i)
for a,b in verts:
    for k in range(4):
        e=canon([(a,0,b,0),Lk.nx((a,0,b,0),k)])
        if e not in out:
            if e in edg: M.AddBoolOr([x[i] for i in edg[e]])
            elif any((v[0],v[2])==(a,b) for s in reg for v in s) and any(e==canon([p,q]) for s in reg for p,q in itertools.combinations(s,2)): feas=False
so=cp_model.CpSolver();so.parameters.max_time_in_seconds=60;so.parameters.num_workers=2
st=so.Solve(M) if feas else cp_model.INFEASIBLE;print('ANSWER (%s):'%mode,so.StatusName(st) if feas else 'INFEASIBLE (an outer wall has no possible piece)',' %.0fs'%(time.time()-t0),flush=True)
if feas and st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
    sol=[s for i,s in enumerate(good) if so.Value(x[i])];v=lambda L:sum(abs(orient(s)) for s in L);print('   filling: %d pieces (was %d), volume %.4f (was %.4f), new pieces %d'%(len(sol),len(reg),v(sol),v(reg),len(set(sol)-set(reg))))
    import pickle;pickle.dump(dict(sol=sol,reg=reg,web=web,S=S,cl=cl),open('sol_%s.pkl'%mode,'wb'))
