from sheet import *
import collections
Rb=float(sys.argv[1]);rng=random.Random(int(sys.argv[2]));mode=sys.argv[3];T=float(sys.argv[4])
d=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3);K=int(Rb)+3
P=[];I={};Bt=[]
for x in itertools.product(range(-K,K+1),repeat=4):
    if sum(x) in(0,1):
        r=np.array(x)@d
        if np.linalg.norm(r)<Rb:I[x]=len(P);P.append(r);Bt.append(x)
nb=[]
for x in Bt:
    s=1 if sum(x)==0 else -1;nb.append([I[y] for i in range(4) for y in [x[:i]+(x[i]+s,)+x[i+1:]] if y in I])
full=[len(q)==4 for q in nb];P=np.array(P)
def cl(nb,full):
    C=[]
    for v,Q in enumerate(nb):
        z,p,m=3*v+1,3*v+2,3*v+3;C+=[[z,p,m],[-z,-p],[-z,-m],[-p,-m]]
        for u in Q:C.append([-p,-(3*u+3)])
        for a,b in itertools.combinations(Q,2):C+=[[-z,-(3*a+2),-(3*b+2)],[-z,-(3*a+3),-(3*b+3)]]
        if full[v]:C+=[[-z]+[3*u+2 for u in Q],[-z]+[3*u+3 for u in Q]]
    return C
six=[np.array(v,float)/np.sqrt(2) for v in((1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1))]
oth={'100':[np.array(v,float) for v in((1,0,0),(0,1,0),(0,0,1))],'111':[d[i] for i in range(4)]}
dirs=six if mode in('all','one') else oth[mode]
bits=[];print(mode,'start',len(nb),'inside',sum(full));t0=time.time();ok=collections.Counter();no=collections.Counter();unk=collections.Counter();step=0;N0=len(nb)
while time.time()-t0<T and step<36 and len(nb)<6000:
    k=0 if mode=='one' else step%len(dirs);n=dirs[k];step+=1;h=P@n;got=None;stat='no'
    ext=np.abs(h).max()
    for tr in range(6):
        c=rng.uniform(-.35,.35)*ext
        for w in(1.,2.5,4.):
            S=Glucose4(bootstrap_with=cl(nb,full)+[[3*v+2] for v in np.where(h>c+w)[0].tolist()]+[[3*v+3] for v in np.where(h<c-w)[0].tolist()]);S.conf_budget(20000);r=S.solve_limited()
            if r:got=lab(S.get_model(),len(nb))
            elif r is None:stat='unknown'
            S.delete()
            if got is not None:break
        if got is not None:break
    if got is None:
        (no if stat=='no' else unk)[k]+=1
        if sum(no.values())+sum(unk.values())>=8:break
        continue
    ok[k]+=1;N=len(nb);nb,new=expand(nb,got);P2=np.zeros((len(nb),3));P2[:N]=P+np.outer(got==1,n)*1.0
    f2=[False]*len(nb);f2[:N]=full
    for v,j in new.items():P2[j]=P[v]+n;f2[j]=full[v]
    P=P2-P2.mean(0);full=f2
bad=sum(1 for q,f in zip(nb,full) if f and len(set(q))!=4)
print(' sheets put in %d, by direction %s | impossible %s | undecided %s | cells %d -> %d | inside cells without 4 links: %d | %.0fs'%(sum(ok.values()),dict(ok),dict(no),dict(unk),N0,len(nb),bad,time.time()-t0),flush=True)
# ways out from an inside cell: growth of the ball of steps
D=dist(nb);o=np.argsort(np.linalg.norm(P,axis=1))[:20];cnt=[np.mean([(D[v]<=r).sum() for v in o]) for r in range(1,9)];print(' cells within 1..8 steps',np.round(cnt,1))
