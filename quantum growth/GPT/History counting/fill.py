from histories import *
import scipy.optimize as opt, scipy.sparse as sp
from scipy.spatial import cKDTree
from pathlib import Path
import json
def det(X,S):
    T=X[np.asarray(S)]
    return np.linalg.det(T[:,1:]-T[:,:1])
def faces(X,S):
    A=np.asarray(S)
    orient=np.sign(det(X,S)).astype(np.int32)
    return np.concatenate([A[:,[k for k in range(5) if k!=i]] for i in range(5)]),np.concatenate([(-1)**i*orient for i in range(5)])
def fill(w,P,r,cut=1.95,maxsp=3.7,limit=15,seed=0):
    X=w.X
    a,b=w.isok(P);Y=X[np.array(P)].mean(1)
    repair=cKDTree(Y[~(a&b)]).query(Y)[0]<r
    region=[q for q,i in zip(P,repair) if i]
    outer=[q for q,i in zip(P,repair) if not i]
    F,g=faces(X,region)
    center=cKDTree(Y[repair])
    vs=sorted(set(F.ravel().tolist()))
    near={v:{u for u in vs if u>v and np.linalg.norm(X[v]-X[u])<cut and w.sp(v,u)<maxsp} for v in vs}
    cand=[]
    for i in vs:
        for j in near[i]:
            B=near[i]&near[j]
            for k in B:
                C=B&near[k]
                for p in C:
                    for q in C&near[p]:cand.append((i,j,k,p,q))
    print('region',len(region),'vertices',len(vs),'cliques',len(cand),flush=True)
    good=[]
    for start in range(0,len(cand),40000):
        cells=np.array(cand[start:start+40000])
        cells=cells[abs(det(X,cells))>0.02]
        cells=cells[center.query(X[cells].mean(1))[0]<.48]
        G,H=w.isok(cells)
        good.extend(map(tuple,cells[G&H].tolist()))
    if not good:return
    # solve for a positive 4-chain with exactly the old oriented boundary, manifold walls and all arrows.
    A,s=faces(X,good)
    allfaces=np.ascontiguousarray(np.vstack([A,F]),dtype=np.int32)
    ids,rev=np.unique(allfaces.view(np.dtype((np.void,16))).ravel(),return_inverse=True)
    L=len(ids);n=len(good)
    bd=np.bincount(rev[len(A):],weights=g,minlength=L)
    row=rev[:len(A)]
    col=np.tile(np.arange(n),5)
    oldedges={x for q in outer for x in itertools.combinations(q,2)}
    vset=set(vs)
    required={tuple(sorted((i,j))) for (i,f),j in w.out.items() if i in vset and j in vset and w.rad[i]<w.R-2} -oldedges
    xtra=collections.defaultdict(list)
    for i,q in enumerate(good):
        for k in itertools.combinations(q,2):
            if k in required:xtra[k].append(i)
    if len(xtra)!=len(required):print('missing',required-set(xtra));return
    S=sp.coo_matrix((s,(row,col)),shape=(L,n)).tocsr()
    if ((S.getnnz(axis=1)==0)&(bd!=0)).any():print('boundary unavailable');return
    # Remove cells that cannot be completed across some wall before solving.
    live=np.ones(n,dtype=bool)
    plus=(s>0);minus=~plus
    for _ in range(100):
        used=live[col]
        pos=np.bincount(row[used&plus],minlength=L)>0
        neg=np.bincount(row[used&minus],minlength=L)>0
        can=np.where(plus,(bd[row]==1)|((bd[row]==0)&neg[row]),(bd[row]==-1)|((bd[row]==0)&pos[row]))
        new=live&can.reshape(5,n).all(0)
        if np.array_equal(new,live):break
        live=new
    print('good',n,'supported',live.sum(),'elapsed',round(time.time()-t0,1),flush=True)
    if not live.any():return
    S=S[:,live];degree=S.getnnz(axis=1)
    if ((degree==0)&(bd!=0)).any():return
    if required:
        T=sp.csr_matrix((np.ones(sum(map(len,xtra.values()))),np.concatenate(list(xtra.values())),np.cumsum([0]+list(map(len,xtra.values())))),shape=(len(required),n))[:,live]
    else:T=sp.csr_matrix((0,live.sum()))
    A=sp.vstack([S[degree>0],abs(S[degree>2]),T],format='csc')
    lo=np.r_[bd[degree>0],np.zeros((degree>2).sum()),np.ones(len(required))]
    hi=np.r_[bd[degree>0],2-abs(bd[degree>2]),np.full(len(required),np.inf)]
    choices=[good[i] for i in np.flatnonzero(live)]
    R=set(region)
    obj=np.array([.01 if q in R else 1. for q in choices]) if seed==0 else np.random.default_rng(seed).uniform(.1,1,len(choices))
    res=opt.milp(obj,integrality=1,bounds=opt.Bounds(0,1),constraints=opt.LinearConstraint(A,lo,hi),options={'time_limit':limit,'mip_rel_gap':.1})
    print(res.message,flush=True)
    if res.x is None:return
    return outer+[q for i,q in enumerate(choices) if res.x[i]>.5]
def verify(w,P,Q):
    a=audit(w,Q)
    assert a['bad_e']==a['bad_l']==a['missing']==a['bad_walls']==0
    a['volume_diff']=float(abs(abs(det(w.X,P)).sum()-abs(det(w.X,Q)).sum())/24)
    assert a['volume_diff']<1e-8
    def bd(Z):
        f,s=faces(w.X,Z);c=collections.Counter()
        for x,g in zip(f,s):c[tuple(x)]+=g
        return {x:g for x,g in c.items() if g}
    assert bd(P)==bd(Q)
    return a
if __name__=='__main__':
    for name in sys.argv[1:]:
        ns,slots,r,cut,seed=name.split('_')
        w=build(tuple(map(int,ns)),tuple(map(int,slots)))
        P=w.pieces()
        print(name,flush=True)
        Q=fill(w,P,float(r),float(cut),seed=int(seed))
        if Q:
            a=verify(w,P,Q)
            print(a,flush=True)
            with open(name+'.json','x') as f:json.dump({'audit':a,'P':P,'Q':Q},f)
