import numpy as np,sys,time
from grow import *
from shape import graph,dims
@njit
def balanced(s,o,f,want):   # balanced swaps between an old row and a new row, bend kept at 10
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
                    if mm-nn==2*n and mm-4*n==want and arc(vt,et,l,r) and valid(vt):out.append((l,r,x,y))
    return out

def flatrows(L):
    n=L**3;s=np.zeros((4*n,2),np.int64)
    for a in range(L):
        for b in range(L):
            for c in range(L):
                i=(a*L+b)*L+c
                for r,(x,y,z) in enumerate(((a,b,c),(a+1,b,c),(a,b+1,c),(a,b,c+1))):s[4*i+r,0]=(x%L*L+y%L)*L+z%L
    return s
@njit
def notsix(e):
    c=np.zeros(len(e),np.int64)
    for i in range(len(e)):c[find(e,i)]+=1
    k=0
    for x in c:
        if x and x!=6:k+=abs(x-6)
    return k
@njit
def run(s,mode,target,seedn,maxtry,th=0.2689):
    np.random.seed(seedn);n=len(s)//4;v,e,nv,ne=base(s,-1,-1);ne0=ne;done=0;tries=0;legal=0;cost=notsix(e)
    while done<target and tries<maxtry:
        tries+=1;l=np.random.randint(len(s));r=np.random.randint(len(s))
        if l//4==r//4:continue
        if l>r:l,r=r,l
        i,g=s[l];j,h=s[r]
        if i==j or not arc(v,e,l,r):continue
        ok=True
        for u in range(4):
            if s[4*(l//4)+u,0]==j or s[4*(r//4)+u,0]==i:ok=False;break
        if not ok:continue
        X=turn[l%4,G[h,r%4]];Y=turn[r%4,G[g,l%4]];x=X[np.random.randint(len(X))];y=Y[np.random.randint(len(Y))]
        vt,et,n0,m0=base(s,l,r)
        nn=n0-attach(vt,10,l//4,n+j,V[l%4,x])-attach(vt,10,r//4,n+i,V[r%4,y])
        mm=m0-attach(et,12,l//4,n+j,E[l%4,x])-attach(et,12,r//4,n+i,E[r%4,y])
        if mm-nn!=2*n or not arc(vt,et,l,r) or not valid(vt):continue
        legal+=1;dX=mm-ne
        if mode==1 and dX!=0:continue
        if mode==2 and np.random.random()>np.exp(th*dX):continue
        if mode==3:
            c=notsix(et)
            if np.random.random()>np.exp(-1.0*(c-cost)):continue
            cost=c
        s[l,0]=j;s[l,1]=x;s[r,0]=i;s[r,1]=y;v,e,nv,ne=base(s,-1,-1);done+=1
    return done,tries,legal,ne-4*n
def look(s,n0,rng):
    A=adj(s);n=len(s)//4;N=2*n;b=[[ (np.array(list(balls(A,o,4).values()))<=r).sum() for r in(1,2,3,4)] for o in range(N)];b=np.array(b);dist=np.mean((b[:,:3]!=[5,17,41]).any(1));lump=set(range(n0,n))|set(range(n+n0,N));cut=sum(w not in lump for u in lump for w in A[u]);return cut,dist,b[:,3].mean(),dims(graph(A),rng)[0]
if __name__=='__main__':
    rng=np.random.default_rng(3);t=time.time()
    for L in(4,5):s=flatrows(L);v,e,nv,ne=base(s,-1,-1);print('flat',2*L**3,'cells: proper',ne-nv==2*L**3 and valid(v),'bend',ne-4*L**3,'legal swaps',len(swaps(s)[1]),'%.0fs'%(time.time()-t),flush=True)
