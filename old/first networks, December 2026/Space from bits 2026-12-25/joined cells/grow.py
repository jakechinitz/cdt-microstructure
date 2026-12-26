import numpy as np,sys,time
from collections import deque
from generate import *
@njit
def moves(s,o,f):   # balanced swaps between an old row and a new row, bend kept at 10
    n=len(s)//4;v,e,nv,ne=base(s,-1,-1);out=[(-1,-1,-1,-1)]
    if ne-nv!=2*n:return out
    for l in range(o):
        if l==f:continue
        i,g=s[l]
        for r in range(o,len(s)):
            j,h=s[r]
            if i==j:continue
            ok=True
            for u in range(4):
                if s[4*(l//4)+u,0]==j or s[4*(r//4)+u,0]==i:ok=False;break
            if not ok or not arc(v,e,l,r):continue
            v0,e0,n0,m0=base(s,l,r)
            for x in turn[l%4,G[h,r%4]]:
                for y in turn[r%4,G[g,l%4]]:
                    vt=v0.copy();nn=n0-attach(vt,10,l//4,n+j,V[l%4,x])-attach(vt,10,r//4,n+i,V[r%4,y])
                    et=e0.copy();mm=m0-attach(et,12,l//4,n+j,E[l%4,x])-attach(et,12,r//4,n+i,E[r%4,y])
                    if mm-nn==2*n and mm-4*n==10 and arc(vt,et,l,r) and valid(vt):out.append((l,r,x,y))
    return out
def adj(s):
    n=len(s)//4;A=[[] for _ in range(2*n)]
    for k in range(len(s)):a=k//4;b=int(s[k,0])+n;A[a].append(b);A[b].append(a)
    return A
def balls(A,o,R=99):
    d={o:0};q=deque([o])
    while q:
        u=q.popleft()
        if d[u]==R:continue
        for w in A[u]:
            if w not in d:d[w]=d[u]+1;q.append(w)
    return d
def grow(N,rng,show=()):
    s=seed.copy();blocks=[0]*5;B=5;res=[]
    while len(s)//2<N:
        o=len(s);cmax=12
        while True:
            f=rng.integers(o);b=join(s,f);m=moves(b,o,f)[1:]
            if m and rng.random()<len(m)/cmax:break
        s=change(b,m[rng.integers(len(m))])
        if len(s)//2 in show:res.append((len(s)//2,s.copy()))
    return s,res
def stats(s,rng):
    A=adj(s);N=len(A);D=[];bl=[]
    for o in rng.choice(N,min(N,60),replace=False):
        d=balls(A,o);v=np.array(list(d.values()));D.append(v.mean());bl.append([(v<=r).sum() for r in(1,2,3,4,6,8)])
    n=N//2;lump=np.r_[np.arange(n)//5,np.arange(n)//5];cut=[sum(lump[w]!=lump[u] for u in np.where(lump==k)[0] for w in A[u]) for k in range(n//5)]
    return np.mean(D),np.mean(bl,0),np.mean(cut),np.bincount(cut)
if __name__=='__main__':
    t=time.time();rng=np.random.default_rng(int(sys.argv[1]));sz=(40,80,160,320,640);R={}
    for k in range(int(sys.argv[2])):
        s,res=grow(int(sys.argv[3]),rng,sz)
        for N,x in res:R.setdefault(N,[]).append(stats(x,rng))
        print('run',k,'%.0fs'%(time.time()-t),flush=True)
        if time.time()-t>float(sys.argv[4]):break
    for N in R:
        print('cells %d mean distance %.2f | within 1,2,3,4,6,8 steps %s | links from a lump to the rest %.1f, how many have each number %s'%(N,np.mean([a[0] for a in R[N]]),np.round(np.mean([a[1] for a in R[N]],0),1),np.mean([a[2] for a in R[N]]),{i:int(c) for i,c in enumerate(R[N][-1][3]) if c}))
    N=np.array(sorted(R));d=np.array([np.mean([a[0] for a in R[n]]) for n in N]);print('growth of mean distance, powers between sizes',np.round(np.diff(np.log(d))/np.diff(np.log(N)),3),'| per doubling adds',np.round(np.diff(d),2))
