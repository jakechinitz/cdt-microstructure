from domain import *
import scipy.optimize as opt
def solve(S,r,cut,maxsp=4.1,R=3.4,limit=9,prefer=False,cap=2):
    print('trial',S,r,cut,maxsp,R,flush=True)
    w=Patch(S,R);P=w.pieces()
    g=list(autos(w,S))
    assert symmetry(P,g)==len(g)
    z=domain(w,P,r,cut,maxsp)
    if z is None:return
    choices,orig,outer,A,lo,hi=z
    assert symmetry(orig,g)==len(g)
    options=set(choices);ix={p:i for i,p in enumerate(choices)}
    row=[];col=[];orbits=[]
    while options:
        p=options.pop()
        orb={tuple(sorted(t[i] for i in p)) for t in g}
        options-=orb
        if not all(q in ix for q in orb):continue
        row.extend(ix[q] for q in orb);col.extend([len(orbits)]*len(orb))
        orbits.append(orb)
    B=sp.csr_matrix((np.ones(len(col)),(row,col)),shape=(len(choices),len(orbits)))
    M=(A@B).tocsc()
    c=B.T@np.array([-1 if q in orig else 1 for q in choices])
    def get(M,lo,hi):
        return opt.milp(c,integrality=1,bounds=opt.Bounds(0,1),constraints=opt.LinearConstraint(M,lo,hi),options={'time_limit':limit,'mip_rel_gap':0.})
    def inspect(x):
        Q=sorted(outer+[p for u,orb in zip(x,orbits) if u>.5 for p in orb])
        assert symmetry(Q,g)==len(g)
        z=analyze(w,P,Q)
        old=sorted(set(P)-set(Q));new=sorted(set(Q)-set(P))
        print('result',len(old),len(new),z['cost'],z['total'],flush=True)
        return dict(old=old,new=new,stats=z)
    x=get(M,lo,hi)
    print('orbits',len(orbits),'status',x.status,'obj',x.fun,flush=True)
    rec=dict(S=S,R=R,r=r,cut=cut,maxsp=maxsp,n=len(orbits),status=x.status)
    if x.x is None:return rec
    if prefer:
        if x.status!=0:return rec
        n=len(c);reach=[set() for _ in w.id]
        for i in np.argsort(-w.tick):
            for j,f in w.nb[i]:
                assert w.tick[j]>w.tick[i]
                reach[i].add(j);reach[i].update(reach[j])
        fixed={e for p in outer for e in comb(p,2)}
        unsupported={};rr=[];cc=[]
        for j,orb in enumerate(orbits):
            for a,b in {e for p in orb for e in comb(p,2)}-fixed:
                if b not in reach[a] and a not in reach[b]:
                    rr.append(unsupported.setdefault((a,b),len(unsupported)))
                    cc.append(j)
        ne=len(unsupported)
        incid=sp.csr_matrix((np.ones(len(cc)),(rr,cc)),shape=(ne,n))
        M=sp.bmat([[M,None],[c[None,:],None],[incid,-sp.diags(np.asarray(incid.sum(1)).ravel())]],format='csc')
        lo=np.r_[lo,round(x.fun),np.full(ne,-np.inf)]
        hi=np.r_[hi,round(x.fun),np.zeros(ne)]
        c=np.r_[np.zeros(n),np.ones(ne)]
        x=get(M,lo,hi)
        rec.update(path_status=x.status,path_obj=x.fun)
        if x.status!=0:return rec
        assert round(x.fun)==np.count_nonzero(incid@(x.x[:n]>.5))
    rec['first']=inspect(x.x)
    if x.status==0:
        # Require one different choice while retaining the exact integer optimum.
        no_good=np.zeros_like(c);no_good[:len(orbits)]=np.where(x.x[:len(orbits)]>.5,1.,-1.)
        M=sp.vstack([M,no_good[None,:],c[None,:]],format='csc')
        y=get(M,np.r_[lo,-np.inf,-np.inf],np.r_[hi,(no_good>0).sum()-1,round(x.fun)])
        rec['tie_status']=y.status
        if y.x is not None:rec['second']=inspect(y.x)
        print('tie search',y.status,flush=True)
        if cap>2:
            more=[];rec['more']=more
            lo=np.r_[lo,-np.inf,-np.inf];hi=np.r_[hi,(no_good>0).sum()-1,round(x.fun)]
            while y.status==0 and len(more)+2<cap:
                no_good[:len(orbits)]=np.where(y.x[:len(orbits)]>.5,1.,-1.)
                M=sp.vstack([M,no_good[None,:]],format='csc')
                lo=np.r_[lo,-np.inf];hi=np.r_[hi,(no_good>0).sum()-1]
                y=get(M,lo,hi)
                if y.x is not None:more.append(inspect(y.x))
            rec['exhausted']=y.status==2
            print('exhausted',rec['exhausted'],flush=True)
    return rec
def run(fname,jobs):
    with open(fname,'x') as out:
        for j in jobs:
            a=solve(*j)
            out.write(json.dumps(a or dict(job=j,empty=True))+'\n');out.flush()
if __name__=='__main__':
    run('symmetric.jsonl',[
        ((1,2,3,4),.75,1.95),
        ((1,2,3),.88,2.16,3.7),
        ((1,2,4),.75,1.95),
        ((1,2,4,8),.75,1.95),
        ((1,2,3,4,5),.75,1.95),
        ((1,2,3,4,8),.75,1.95,4.1,4.)
    ])
