import sys,os,time;sys.argv=['x'];os.chdir('/tmp/exact');sys.path[:0]=['/tmp/point','/tmp/patch','/tmp/exact']
from pt import *
from strain import swap as _s,moves
import numpy as np
from scipy.optimize import linprog
P24=list(itertools.permutations(range(4)));pid={p:i for i,p in enumerate(P24)};ADJ=np.array([[pid[tuple(p[j] for j in o)] for p in P24] for o in ((1,0,2,3),(0,2,1,3),(0,1,3,2))])
import hashlib
def mix(*a):
    r=np.zeros_like(a[0]);
    for i,x in enumerate(a): r=(r*np.uint64(6364136223846793005)+x+np.uint64(1442695040888963407*(i+1)%2**63));r^=r>>np.uint64(29);r*=np.uint64(0xBF58476D1CE4E5B9);r^=r>>np.uint64(32)
    return r
_r=random.Random(7);WORDS=[[0,1],[0,2],[0,3],[0,1,2],[0,1,2,3],[0,1,0,3]]+[[_r.choice([0,0,1,2,3]) for _ in range(_r.randint(4,9))] for _ in range(14)]
def key(s,rounds=14): # name of the web that does not depend on labels
    n=len(s)//4;X=np.zeros(48*n,int)
    for (a,r),(b,g) in s.items():
        G=PERM[g]
        for i,p in enumerate(P24):
            if p[0]==r: j=pid[tuple(G[x] for x in p)];X[24*a+i]=24*(n+b)+j;X[24*(n+b)+j]=24*a+i
    base=24*np.arange(2*n)[:,None];A=[(base+ADJ[k][None]).ravel() for k in range(3)];h=np.ones(48*n,np.uint64);gens=[X]+A
    for w in WORDS:
        p=np.arange(48*n)
        for g_ in w: p=gens[g_][p]
        L=np.zeros(48*n,np.uint64);q=p.copy();k_=1;idx=np.arange(48*n)
        while (L==0).any():
            hit=(q==idx)&(L==0);L[hit]=k_;q=p[q];k_+=1
        with np.errstate(over='ignore'): h=mix(h,L)
    with np.errstate(over='ignore'):
        for _ in range(rounds): h=mix(h,h[X],h[A[0]],h[A[1]],h[A[2]])
    return hashlib.md5(np.sort(h).tobytes()).hexdigest()[:12]
def swp(s,m):
    a,p,a2,p2,k1,k2=m;t=dict(s);b,g=s[a,p];b2,g2=s[a2,p2];q=PERM[g][p];q2=PERM[g2][p2];al=lambda x,y:[h for h in range(12) if PERM[h][x]==y];t[a,p]=(b2,al(p,q2)[k1]);t[a2,p2]=(b,al(p2,q)[k2]);return t
f0=load('f2x2x2');t0=time.time();ent=Counter();rep={}
for k in f0:
    for xk in range(3): z=insert(f0,k,xk);c=key(z);ent[c]+=1;rep.setdefault(c,z)
print('flat 16: joinings lead to classes',dict(ent),'entry in saved list equals',key(load('p2x2x2')))
cls=dict(rep);todo=list(rep);mv={}
while todo:
    c=todo.pop();s=cls[c];L=[]
    for m in moves(s):
        z=swp(s,m);d=key(z);L.append((m,d))
        if d not in cls: cls[d]=z;todo.append(d)
    mv[c]=L
print('webs of 26 cells',len(cls),'%.0fs'%(time.time()-t0),flush=True)
up={};K36=set()
for c,s in cls.items():
    up[c]=[(k,xk,key(insert(s,k,xk))) for k in s for xk in range(3)];K36|={u[2] for u in up[c]}
print('webs of 36 cells one joining away',len(K36),'%.0fs'%(time.time()-t0),flush=True)
import pickle;pickle.dump((f0,cls,mv,up,ent),open('/tmp/lock/small.pkl','wb'))
