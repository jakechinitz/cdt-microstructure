from bend import *
from ortools.sat.python import cp_model
def orient(X,ss): P=X[np.array(ss)];return np.linalg.det(P[:,1:]-P[:,:1])
def walls(X,ss): return [[(s[:i]+s[i+1:],int(g*(-1)**i)) for i in range(5)] for s,g in zip(ss,np.sign(orient(X,ss)))]
def fix(w,P,r,tl):
    X=w.X;a,b=w.isok(P);bad=[p for p,q in zip(P,a&b) if not q];aj={q for p in P for q in itertools.combinations(p,2)};g=w.rad<w.R-2.;C=X[np.array(P)].mean(1);cb=[X[list(p)].mean(0) for p in bad]+[(X[i]+X[j])/2 for (i,f),j in w.out.items() if j is not None and g[i] and w.rad[j]<w.R-1.3 and (min(i,j),max(i,j)) not in aj]
    if not cb: return P,'nothing to do'
    near=(np.linalg.norm(C[:,None]-np.array(cb)[None],axis=2)<r).any(1);reg=[p for p,q in zip(P,near) if q];rs=set(reg);CR=C[near];bd=collections.Counter()
    for l in walls(X,reg):
        for u,s_ in l: bd[u]+=s_
    vs=sorted({v for s in reg for v in s});nb={v:[u for u in vs if u>v and np.linalg.norm(X[u]-X[v])<2.45 and w.sp(v,u)<3.7] for v in vs};ns_={v:set(nb[v]) for v in vs};good=[];cand=[]
    def flush():
        if not cand: return
        k=abs(orient(X,cand))>.03;cc=[s for s,q in zip(cand,k) if q];cand.clear()
        if cc:
            c=X[np.array(cc)].mean(1);cc=[s for s,z in zip(cc,c) if np.linalg.norm(CR-z,axis=1).min()<.45]
            if cc: a,b=w.isok(cc);good.extend(s for s,q in zip(cc,a&b) if q)
    for v in vs:
        for a_,b_ in itertools.combinations(nb[v],2):
            if b_ in ns_[a_]:
                C2=[c for c in nb[b_] if c in ns_[a_] and c in ns_[v]]
                for c,d in itertools.combinations(C2,2):
                    if d in ns_[c]: cand.append((v,a_,b_,c,d))
        if len(cand)>60000: flush()
    flush();M=cp_model.CpModel();x=[M.NewBoolVar('') for _ in good];side=collections.defaultdict(list);ed=collections.defaultdict(list)
    for i,(s,l) in enumerate(zip(good,walls(X,good))):
        for u,g_ in l: side[u].append((i,g_))
        for q in itertools.combinations(s,2): ed[q].append(i)
        M.AddHint(x[i],int(s in rs))
    info='region %d candidates %d'%(len(reg),len(good))
    for u in set(side)|{u for u in bd if bd[u]}:
        l=side.get(u,[])
        if not l: return None,info+' an outer wall has no possible piece'
        M.Add(sum(g_*x[i] for i,g_ in l)==bd.get(u,0))
        for sg in (1,-1):
            q=[x[i] for i,g_ in l if g_==sg]
            if len(q)>1: M.AddAtMostOne(q)
    oe={q for s in P if s not in rs for q in itertools.combinations(s,2)};inreg=set(vs)
    for (i,f),j in w.out.items():
        if j is None or not g[i]: continue
        q=(min(i,j),max(i,j))
        if q not in oe and i in inreg and j in inreg:
            if q in ed: M.AddBoolOr([x[z] for z in ed[q]])
            else: return None,info+' an output has no possible piece'
    so=cp_model.CpSolver();so.parameters.max_time_in_seconds=tl;so.parameters.num_workers=2;st=so.Solve(M);info+=' '+so.StatusName(st)
    return ([s for s in P if s not in rs]+[s for i,s in enumerate(good) if so.Value(x[i])],info) if st in (2,4) else (None,info)
def report(w,P,Q,nm):
    X=w.X;a,b=w.isok(Q);cn=collections.Counter()
    for l in walls(X,Q):
        for u,g_ in l: cn[u,g_]+=1
    bw=sum(1 for (u,g_) in cn if (w.rad[list(u)]<w.R-2.1).all() and not(cn[u,1]==1 and cn[u,-1]==1));aj={q for p in Q for q in itertools.combinations(p,2)};g=w.rad<w.R-2.;mis=sum((min(i,j),max(i,j)) not in aj for (i,f),j in w.out.items() if j is not None and g[i] and w.rad[j]<w.R-1.3)
    S='cost %.2f, bending to %.2f links from the edge'%bend(w,Q)[:2] if a.all() else ''
    print('  CHECK %s: pieces %d impossible imag %d real %d | bad walls %d | outputs not joined %d | volume %.4f was %.4f | %s  %.0fs'%(nm,len(Q),(~a).sum(),(~b).sum(),bw,mis,abs(orient(X,Q)).sum()/24,abs(orient(X,P)).sum()/24,S,time.time()-t0),flush=True)
if __name__=='__main__':
    for z in sys.argv[2:]:
        kind,m,r=z.split(',');w=Web(kind,'mirror',int(m));P=w.pieces();a,b=w.isok(P);g=w.rad<w.R-2.;print('%s size %s: impossible imag %d real %d | inputs %s outputs %s late %d'%(kind,m,(~a).sum(),(~b).sum(),dict(sorted(collections.Counter(len(w.pv[i]) for i in np.nonzero(g)[0]).items())),dict(sorted(collections.Counter(len(w.nb[i]) for i in np.nonzero(g)[0]).items())),len(w.late)),flush=True);Q,i=fix(w,P,float(r),float(sys.argv[1]));print('  ',i,flush=True)
        if Q: report(w,P,Q,kind+' '+m)
