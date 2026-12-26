from sheet import *
import collections
from pysat.examples.rc2 import RC2
from pysat.formula import WCNF
Rb=float(sys.argv[1]);rng=random.Random(int(sys.argv[2]));mode=sys.argv[3];T=float(sys.argv[4])
s2=np.sqrt(2);K=int(Rb*s2/4)+2;S=set()
base=[tuple(p[i]*q[i] for i in range(3)) for p in itertools.permutations((0,1,2)) for q in itertools.product((1,-1),repeat=3)]
for c in itertools.product(range(-K,K+1),repeat=3):
    for h in(0,2):
        for v in base:
            x=tuple(4*c[i]+h+v[i] for i in range(3))
            if np.linalg.norm(x)<Rb*s2:S.add(x)
Bt=sorted(S);I={x:i for i,x in enumerate(Bt)};E=[e for e in itertools.product((-1,0,1),repeat=3) if sum(map(abs,e))==2]
nb=[[I[y] for e in E for y in [tuple(x[i]+e[i] for i in range(3))] if y in I] for x in Bt];P=np.array(Bt,float)/s2
full=[len(q)==4 for q in nb];print('most links',max(map(len,nb)))
def loops(nb,l,full):
    z=set(np.where(l==0)[0].tolist());seen=set();L=[]
    for s in z:
        if s in seen:continue
        st=[s];comp=[];seen.add(s)
        while st:
            v=st.pop();comp.append(v)
            for u in nb[v]:
                if u in z and u not in seen:seen.add(u);st.append(u)
        if all(full[v] for v in comp) and all(sum(u in z for u in nb[v])==2 for v in comp):L.append(len(comp))
    return L
LP=[];NF=[0]
def ballexp(nb,P):
    D=dist(nb);o=np.argsort(np.linalg.norm(P,axis=1))[:20];c=[np.mean([(D[v]<=r).sum() for v in o]) for r in(4,8)];return c+[np.log(c[1]/c[0])/np.log(2)]
def cl(nb,full):
    C=[]
    for v,Q in enumerate(nb):
        z,p,m=3*v+1,3*v+2,3*v+3;C+=[[z,p,m],[-z,-p],[-z,-m],[-p,-m]]
        for u in Q:C.append([-p,-(3*u+3)])
        for a,b in itertools.combinations(Q,2):C+=[[-z,-(3*a+2),-(3*b+2)],[-z,-(3*a+3),-(3*b+3)]]
        if full[v]:C+=[[-z]+[3*u+2 for u in Q],[-z]+[3*u+3 for u in Q]]
    return C
six=[np.array(v,float)/np.sqrt(2) for v in((1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1))]

dirs=[np.array(v,float)/np.linalg.norm(v) for v in {'100':[(1,0,0),(0,1,0),(0,0,1)],'110':[(1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1)],'111':[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]}[mode]];d=None
size=[];X=np.array(Bt);W6=np.stack([X[:,0]+X[:,1],X[:,0]-X[:,1],X[:,0]+X[:,2],X[:,0]-X[:,2],X[:,1]+X[:,2],X[:,1]-X[:,2]],1);Bits=np.concatenate([(W6[:,[i]]>4*np.arange(-9,10)[None,:]).astype(np.int8) for i in range(6)],1);print(mode,'start',len(nb),'inside',sum(full));t0=time.time();ok=collections.Counter();no=collections.Counter();unk=collections.Counter();step=0;N0=len(nb)
print(' start: cells within 4, 8 steps, exponent',np.round(ballexp(nb,P),2))
while time.time()-t0<T and step<36 and len(nb)<6000:
    k=0 if mode=='one' else step%len(dirs);n=dirs[k];step+=1;h=P@n;got=None;stat='no'
    ext=np.abs(h).max()
    for tr in range(6):
        c=rng.uniform(-.35,.35)*ext
        for w in(1.,2.5,4.):
            H=cl(nb,full);keep=np.abs(h-c)<=w
            H+=[[3*v+2] for v in np.where(h>c+w)[0].tolist()]+[[3*v+3] for v in np.where(h<c-w)[0].tolist()]
            S=Glucose4(bootstrap_with=H);S.conf_budget(20000);r=S.solve_limited();S.delete()
            if r is None:stat='unknown'
            if r:
                W=WCNF()
                for q in H:W.append(q)
                for v in np.where(keep)[0].tolist():W.append([-(3*v+1)],weight=1)
                import signal
                def al(*_):raise TimeoutError
                signal.signal(signal.SIGALRM,al);signal.alarm(12)
                try:
                    with RC2(W) as R:got=lab(R.compute(),len(nb))
                except TimeoutError:stat='unknown'
                signal.alarm(0)
            if got is not None:break
        if got is not None:break
    if got is None:
        (no if stat=='no' else unk)[k]+=1
        if sum(no.values())+sum(unk.values())>=8:break
        continue
    ok[k]+=1;LP+=loops(nb,got,full);NF[0]+=int(sum(got[v]==0 and full[v] for v in range(len(nb))));N=len(nb);size.append(int((got==0).sum()));Bits=np.c_[Bits,(got==1).astype(np.int8)];nb,new=expand(nb,got);Bits=np.r_[Bits,Bits[list(new.keys())]];Bits[N:,-1]=1;P2=np.zeros((len(nb),3));P2[:N]=P+np.outer(got==1,n)*1.0
    f2=[False]*len(nb);f2[:N]=full
    for v,j in new.items():P2[j]=P[v]+n;f2[j]=full[v]
    P=P2-P2.mean(0);full=f2
bad=sum(1 for q,f in zip(nb,full) if f and len(set(q))!=4)
print(' sheets put in %d, by direction %s | impossible %s | undecided %s | cells %d -> %d | inside cells without 4 links: %d | %.0fs'%(sum(ok.values()),dict(ok),dict(no),dict(unk),N0,len(nb),bad,time.time()-t0),flush=True)
# ways out from an inside cell: growth of the ball of steps
D=dist(nb);o=np.argsort(np.linalg.norm(P,axis=1))[:20];cnt=[np.mean([(D[v]<=r).sum() for v in o]) for r in range(1,9)];print(' cells within 1..8 steps',np.round(cnt,1))
print(' doubled per sheet',size)
o=np.argsort(np.linalg.norm(P,axis=1))[:60];bad=0;tot=0
for v in o:
    for u in o:
        if D[v,u]<=6:tot+=1;bad+=int((Bits[v]!=Bits[u]).sum()!=D[v,u])
print(' near the middle: pairs where steps differ from bits %d of %d'%(bad,tot))
print(' END exponent',np.round(ballexp(nb,P),2),'| closed loops %d of doubled inside cells %d: %.3f per cell, lengths %s'%(len(LP),NF[0],len(LP)/max(NF[0],1),dict(collections.Counter(LP))))
