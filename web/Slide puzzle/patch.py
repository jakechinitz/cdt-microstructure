import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..'))
import sys;from lib import *
from ortools.sat.python import cp_model
m=int(sys.argv[1]);r=float(sys.argv[2]);tl=float(sys.argv[3])
src=open(_R+'/web/Whole slide/half.py').read();ns={};exec(src[:src.index('def test(')],ns);V,X,T,out,rad,R=ns['build'](0,1,2,m,R=4.2);t0=time.time()
VT=[tuple(int(z) for z in v) for v in V];ix={v:i for i,v in enumerate(VT)};n=len(V);tick=V.sum(1)
Lk=Links(lambda v,k:(0,1,0,0) if k==0 and v[0]==0 and all(0<=v[x]<m for x in (1,2,3)) else None)
T=np.sort(T,1);T=T[(rad[T]<R-1.1).all(1)];web=[tuple(t) for t in T.tolist()];cache={}
def sp(a,b):
    if a>b:a,b=b,a
    if (a,b) not in cache: cache[a,b]=Lk.sp(VT[a],VT[b])
    return cache[a,b]
def isok(ss):
    if not ss: return np.zeros(0,bool),np.zeros(0,bool)
    D=np.zeros((len(ss),5,5))
    for q,s in enumerate(ss):
        for i in range(5):
            for j in range(i+1,5): D[q,i,j]=D[q,j,i]=sp(s[i],s[j])
    nn=np.isnan(D).any((1,2));x,y=eigs(np.nan_to_num(D),tick[np.array(ss)].astype(float));return (x[:,0]>1e-3)&~nn,(y[:,0]<-1e-3)&(y[:,1]>1e-3)&~nn
im,re=isok(web);bad=[s for s,a,b in zip(web,im,re) if not(a and b)];CW=X[np.array(web)].mean(1);CB=X[np.array(bad)].mean(1)
print('size %d | pieces %d impossible %d (imaginary %d real %d)'%(m,len(web),len(bad),(~im).sum(),(~re).sum()),flush=True)
near=(np.linalg.norm(CW[:,None]-CB[None],axis=2)<r).any(1);reg=[s for s,k in zip(web,near) if k];rs=set(reg)
def walls(ss):
    P=X[np.array(ss)];o=np.sign(np.linalg.det(P[:,1:]-P[:,:1]));return [[(s[:i]+s[i+1:],int(g*(-1)**i)) for i in range(5)] for s,g in zip(ss,o)]
bd=collections.Counter()
for l in walls(reg):
    for w,g in l: bd[w]+=g
CR=CW[near];vs=sorted({v for s in reg for v in s});DM=2.45;nb={v:[w for w in vs if w>v and np.linalg.norm(X[w]-X[v])<DM and sp(v,w)<3.7] for v in vs};ns_={v:set(nb[v]) for v in vs}
cand=[];good=[]
def flush():
    global cand
    if not cand: return
    P=X[np.array(cand)];vol=np.linalg.det(P[:,1:]-P[:,:1]);C=P.mean(1);k=abs(vol)>.03;cc=[s for s,q in zip(cand,k) if q];C=C[k]
    if cc:
        k=np.array([np.linalg.norm(CR-c,axis=1).min()<.45 for c in C]);cc=[s for s,q in zip(cc,k) if q]
        a,b=isok(cc);good.extend(s for s,q in zip(cc,a&b) if q)
    cand=[]
for v in vs:
    for a,b in itertools.combinations(nb[v],2):
        if b in ns_[a]:
            C=[c for c in nb[b] if c in ns_[a] and c in ns_[v]]
            for c,d in itertools.combinations(C,2):
                if d in ns_[c]: cand.append((v,a,b,c,d))
    if len(cand)>60000: flush()
flush();print('region %d pieces, events %d, possible candidates %d  %.0fs'%(len(reg),len(vs),len(good),time.time()-t0),flush=True)
M=cp_model.CpModel();x=[M.NewBoolVar('') for _ in good];side=collections.defaultdict(list);ed=collections.defaultdict(list)
for i,(s,l) in enumerate(zip(good,walls(good))):
    for w,g in l: side[w].append((i,g))
    for a,b in itertools.combinations(s,2): ed[a,b].append(i)
    if s in rs: M.AddHint(x[i],1)
feas=True
for w in set(side)|{w for w in bd if bd[w]}:
    l=side.get(w,[])
    if not l: feas=False;break
    M.Add(sum(g*x[i] for i,g in l)==bd.get(w,0))
    for sg in (1,-1):
        q=[x[i] for i,g in l if g==sg]
        if len(q)>1: M.AddAtMostOne(q)
oe={p for s in web if s not in rs for p in itertools.combinations(s,2)};re_={p for s in reg for p in itertools.combinations(s,2)}
for (i,k),j in out.items():
    if j is None: continue
    p=(min(i,j),max(i,j))
    if p in re_ and p not in oe:
        if p in ed: M.AddBoolOr([x[q] for q in ed[p]])
        else: feas=False
if not feas: print('ANSWER: INFEASIBLE (outer wall or output with no possible piece)');sys.exit()
so=cp_model.CpSolver();so.parameters.max_time_in_seconds=tl;so.parameters.num_workers=2;st=so.Solve(M);print('ANSWER:',so.StatusName(st),' %.0fs'%(time.time()-t0),flush=True)
if st in (2,4):
    sol=[s for i,s in enumerate(good) if so.Value(x[i])];full=[s for s in web if s not in rs]+sol;a,b=isok(full);cn=collections.Counter()
    for l in walls(full):
        for w,g in l: cn[w,g]+=1
    ins={s for s in full if (rad[list(s)]<R-2.2).all()}|set(sol);bw=sum(1 for l in walls(list(ins)) for w,g in l if not(cn[w,1]==1 and cn[w,-1]==1));v=lambda L:abs(np.linalg.det(X[np.array(L)][:,1:]-X[np.array(L)][:,:1])).sum()
    ae={p for s in full for p in itertools.combinations(s,2)};mis=sum(1 for (i,k),j in out.items() if j is not None and rad[i]<R-2.2 and (min(i,j),max(i,j)) not in ae)
    print('CHECK whole patch: pieces %d impossible imaginary %d real %d | bad walls %d | outputs not joined %d | volume %.4f was %.4f | new-part pieces with same-tick pair %d'%(len(full),(~a).sum(),(~b).sum(),bw,mis,v(full),v(web),sum(len(set(tick[list(s)]))<5 for s in sol)))
    np.savez('patch%d.npz'%m,V=V,X=X,full=np.array(full),tick=tick)
