import sys,pickle,os;sys.argv=['x'];os.chdir('/tmp/exact');sys.path[:0]=['/tmp/point','/tmp/patch','/tmp/exact']
from pt import *
import numpy as np
L0,u0,L1,m1,u1,n2,A,n1=pickle.load(open('/tmp/begin/begin.pkl','rb'))
print('5!*12^5/497664 =',120*12**5/497664,'(symmetries kept by the search: one web only if this is 240/4 = 60)')
for c,s in L1.items():
    P,t=points(s);tt=Counter(t[p] for p in set(P.values()));b=sum((2-x/2)*k for x,k in tt.items())/2
    if b<=2: print('20 cells, bend',b,'corners per point',dict(sorted(tt.items())),'symmetries',A[c],'swaps',len(m1[c]))
ids=list(L0)+list(L1)+[c for c in n2 if c not in L1];ix={c:i for i,c in enumerate(ids)};lay=np.array([0]*len(L0)+[1]*len(L1)+[2]*(len(ids)-len(L0)-len(L1)));w=np.array([1/A[c] for c in ids]);s0=next(iter(L0))
pts={c:points(s) for c,s in {**L0,**L1}.items()}
def eqs(t,h,sg,beta):
    R=[]
    for c,s in {**L0,**L1}.items():
        P,tt=pts[c];D={p:np.zeros(len(ids)) for p in set(P.values())}
        for p in D: D[p][ix[c]]-=beta/2*(2-tt[p]/2)
        for m,d in m1.get(c,[]):
            F=facepts(P,s,m[:2])|facepts(P,s,m[2:4])
            for p in F: D[p][ix[c]]+=t/len(F);D[p][ix[d]]-=t/len(F)
        for k,xk,d in (u0 if c in L0 else u1)[c]:
            F=facepts(P,s,k)
            for p in F: D[p][ix[c]]+=sg*h/18;D[p][ix[d]]-=sg*h/18
        if c in n1 and c not in L0: # two smallest webs joined: two ways back, seam points shared equally
            back=2;seam=[p for p in D if tt[p]>2]
            assert len(seam)==6
            for p in seam: D[p][ix[c]]+=sg*h*back/6;D[p][ix[s0]]-=sg*h*back/6
        R+=list(D.values())
    return np.unique(np.round(np.array(R),13),axis=0)
def past(t,h,sg,beta):
    E=eqs(t,h,sg,beta)/np.sqrt(w);U,S,V=np.linalg.svd(E);r=(S>1e-10*S[0]).sum();K=V[r:];s=np.zeros(len(ids));s[ix[s0]]=1;phi=K.T@(K@s);n=phi@phi
    f=[(phi[lay==k]**2).sum()/n for k in range(3)];return len(E),r,n,f
print('unknowns',len(ids),[int((lay==k).sum()) for k in range(3)])
for nm,sg,b in (('rule',-1,.26893),('bend off',-1,0.),('wrong sign',1,.26893)):
    for h in (.05,.1,.2,.5,1.):
        e,r,n,f=past(.514,h,sg,b);print('%-10s h %.2f equations %d free %d | part of the start that survives %.3f | weight at 10, 20, 30 cells: %.3f %.3f %.3f'%(nm,h,e,len(ids)-r,n,*f))
print('---- closer look')
import subprocess
_p=pts
from chk import *
pts=_p
for c,s in L1.items():
    P,t=points(s)
    if set(t[p] for p in set(P.values()))=={4}:
        n=len(s)//4;back={(b,PERM[g][p]):(a,p) for (a,p),(b,g) in s.items()};seen=set();ln=[];cyc=[]
        for c0 in range(2*n):
            for st in itertools.permutations(range(4),3):
                x=(c0,)+st
                if x in seen: continue
                k=0;row=Counter()
                while x not in seen:
                    seen.add(x);k+=1;cc,i,pv,l=x;r=6-i-pv-l
                    if cc<n: b,g=s[cc,r];G=PERM[g];row[cc,r]+=1;x=(n+b,G[r],G[i],G[l])
                    else: a,p=back[cc-n,r];G=INV[s[a,p][1]];row[a,p]-=1;x=(a,p,G[i],G[l])
                ln.append(k);cyc.append(row)
        print('balanced 20-cell web: loop lengths',{k:v//2 for k,v in Counter(ln).items()})
        # holes: cycles of the web not filled by loops (0 means simply connected at the level of counting)
        ed=sorted(s);E=np.array([[r[k] for k in ed] for r in cyc]);inc=np.zeros((2*n,len(ed)))
        for j,(a,p) in enumerate(ed): inc[a,j]-=1;inc[n+s[a,p][0],j]+=1
        print('  independent holes:',len(ed)-np.linalg.matrix_rank(inc)-np.linalg.matrix_rank(E));pickle.dump(s,open('/tmp/begin/balanced20.pkl','wb'));G20=s
        # all neighbours by one more joining: smallest busiest point
# why the start dies: solve only the start web's own points plus the joined web's
E=eqs(.514,.2,-1,.26893);N=len(ids)
for nm,sel in (('start only',list(L0)),('start and the two-joined web',list(L0)+list(n1))):
    pass
def total(t,h,sg,beta,M):
    R=[]
    for c,s in {**L0,**L1}.items():
        r=np.zeros(N);P,tt=pts[c];b=sum(2-tt[p]/2 for p in set(P.values()))/2;r[ix[c]]+=M-beta*b
        for m,d in m1.get(c,[]): r[ix[c]]+=t;r[ix[d]]-=t
        for k,xk,d in (u0 if c in L0 else u1)[c]: r[ix[c]]+=sg*h/3;r[ix[d]]-=sg*h/3
        if c in n1: r[ix[c]]+=sg*h*2;r[ix[s0]]-=sg*h*2
        R.append(r)
    E=np.array(R)/np.sqrt(w);U,S,V=np.linalg.svd(E);k=(S>1e-10*S[0]).sum();K=V[k:];s=np.zeros(N);s[ix[s0]]=1;phi=K.T@(K@s);n=phi@phi;return len(E),k,n,[(phi[lay==q]**2).sum()/n for q in range(3)]
print('---- only the whole web balanced (exploratory)')
for nm,sg,b,M in (('rule',-1,.26893,0),('bend off',-1,0.,0),('wrong sign',1,.26893,0),('rule, contents 2.69',-1,.26893,2.6893)):
    for h in (.05,.2,1.): e,r,n,f=total(.514,h,sg,b,M);print('%-20s h %.2f | start surviving %.4f | weight at 10, 20, 30 cells %.3f %.3f %.3f'%(nm,h,n,*f))
