"""Conditional follow-up only. Enumerate all one-step children of the least crowded web."""
from fifth_build import g,here,where,njit,turns,u,b,h,splice,np
from scipy.sparse.csgraph import shortest_path
from collections import Counter
import csv
@njit
def small(v):
    cnt=np.zeros(len(v),np.int64)
    for i in range(len(v)):
        x=g.find(v,i);cnt[x]+=1
        if cnt[x]>10:return False
    return True
@njit(nogil=True)
def enumerate_one(a):
    L=len(a);n=L//4+5
    assert n<=60
    t=np.empty((L+20,2),np.int64)
    t[:L]=a;t[L:]=g.seed;t[L:,0]+=n-5
    number=0;out=[];mask=np.empty((L+20,4),np.int64)
    for f in range(L):
        t[f,0]=n-5+b;t[f,1]=turns[f%4]
        t[L+u,0]=a[f,0];t[L+u,1]=splice[f%4,a[f,1]]
        v,e,nv,ne=g.base(t,-1,-1)
        assert ne==4*n+14 and g.valid(v)
        ids=np.full(len(e),-1,np.int64);k=0
        for l in range(len(t)):
            mask[l,0]=0;mask[l,1]=0;mask[l,2]=0;mask[l,3]=0
            for w in range(6):
                x=g.find(e,12*(l//4)+g.E[l%4,0,w,0])
                if ids[x]<0:ids[x]=k;k+=1
                mask[l,ids[x]//64]|=1<<(ids[x]%64)
        for l in range(L):
            if l==f:continue
            i=t[l,0];p=t[l,1]
            for r in range(L,L+20):
                if ((mask[l,0]&mask[r,0])|(mask[l,1]&mask[r,1])|(mask[l,2]&mask[r,2])|(mask[l,3]&mask[r,3]))==0:continue
                j=t[r,0];q=t[r,1]
                if i==j:continue
                ok=True
                for w in range(4):
                    if t[4*(l//4)+w,0]==j or t[4*(r//4)+w,0]==i:ok=False;break
                if not ok or not g.arc(v,e,l,r):continue
                v0,e0,n0,m0=g.base(t,l,r)
                for x in g.turn[l%4,g.G[q,r%4]]:
                    for y in g.turn[r%4,g.G[p,l%4]]:
                        et=e0.copy()
                        mm=m0-g.attach(et,12,l//4,n+j,g.E[l%4,x])-g.attach(et,12,r//4,n+i,g.E[r%4,y])
                        if mm!=4*n+10:continue
                        vt=v0.copy()
                        nn=n0-g.attach(vt,10,l//4,n+j,g.V[l%4,x])-g.attach(vt,10,r//4,n+i,g.V[r%4,y])
                        if mm-nn!=2*n or not g.arc(vt,et,l,r) or not g.valid(vt):continue
                        t[l,0]=j;t[l,1]=x;t[r,0]=i;t[r,1]=y
                        number+=1
                        if small(vt):out.append(t.copy())
                        t[l,0]=i;t[l,1]=p;t[r,0]=j;t[r,1]=q
        t[f]=a[f]
    return number,out

def check(a):
    n=len(a)//4;N=2*n
    adj=np.zeros((N,N))
    for f,(j,_) in enumerate(a):adj[f//4,j+n]=adj[j+n,f//4]=1
    assert (adj.sum(0)==4).all()
    D=shortest_path(adj,directed=False,unweighted=True)
    dist=D.sum(axis=1).argmin()
    shells=np.bincount(D[dist].astype(int))
    L=np.linalg.eigvalsh(4*np.eye(N)-adj)
    return D.max(),D.mean(),L[1],shells.max(),'-'.join(map(str,shells))
def trial():
    a=g.seed
    table={}
    with open(here/'fifth_chain.csv','x',newline='') as f:
        wr=csv.writer(f);wr.writerow('N diameter mean_distance gap widest_shell shells total allowed children'.split())
        while True:
            n=len(a)//2;table[str(n)]=a
            measurements=check(a)
            if n>=120:
                print(n,measurements,flush=True);wr.writerow([n,*measurements,'','','']);break
            number,raw=enumerate_one(a)
            C={g.key(t):t for t in raw}
            print(n,measurements[:4],number,len(raw),len(C),flush=True)
            wr.writerow([n,*measurements,number,len(raw),len(C)]);f.flush()
            if len(C)!=1:break
            a=next(iter(C.values()))
    np.savez_compressed(here/'fifth_chain.npz',**table)
if __name__=='__main__':trial()
