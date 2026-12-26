"""Does a uniform rank-dependent port rotation lift this flag graph to H.9a?"""
from itertools import combinations,product,permutations
import numpy as np,csv
from numba import njit
import spatial
mid={p:i+4 for i,p in enumerate(combinations(range(4),2))}
def M(r,i):return mid[tuple(sorted((r,i)))]
e=[(a,b,c) for a,b in combinations(range(4),2) for c in range(4) if c not in (a,b)]
def E(a,b,c):return e.index((min(a,b),max(a,b),c))
def patterns():
    data=[]
    for r in range(4):
        other=[i for i in range(4) if i!=r];faces=[]
        for h in range(3):
            g=dict(zip(other,other[h:]+other[:h]))
            v=[p for i in other for p in [(i,M(r,g[i])),(M(r,i),g[i])]]
            ed=[(E(r,i,j),E(r,g[j],g[i])) for i in other for j in other if i!=j]
            faces.append(v+ed)
        data.append(faces)
    return np.array(data,np.int32)
@njit
def root(p,x):
    while p[x]!=x:
        p[x]=p[p[x]];x=p[x]
    return x
@njit
def audit(G,patterns,turns):
    n=len(G);col=np.zeros(n,np.int32);queue=col.copy()
    b=1;col[0]=1
    for t in range(n):
        i=queue[t]
        for j in G[i]:
            if col[j]==0:
                col[j]=-col[i];queue[b]=j;b+=1
            assert col[j]==-col[i]
    assert b==n
    ans=np.zeros((len(turns),3),np.int32)
    for l in range(len(turns)):
        p=np.arange(22*n,dtype=np.int32);nv=10*n;ne=12*n
        for i in range(n):
            if col[i]!=1:continue
            for r in range(4):
                j=G[i,r]
                for k in range(12):
                    x,y=patterns[r,turns[l,r],k];off=10 if k>=6 else 0
                    a=root(p,22*i+x+off);b=root(p,22*j+y+off)
                    if a!=b:
                        p[a]=b
                        if k>=6:ne-=1
                        else:nv-=1
        pinch=0
        for i in range(n):
            bad=0
            for k in range(10):
                a=root(p,22*i+k)
                for z in range(k):
                    if a==root(p,22*i+z):bad=1
            pinch+=bad
        ans[l,0]=nv;ans[l,1]=ne;ans[l,2]=pinch
    return ans
if __name__=='__main__':
    old=spatial.distances
    turns=np.array(list(product(range(3),repeat=4)))
    def read(G,sources,flag):
        if flag:
            a=audit(G,patterns(),turns)
            ok=(a[:,0]-a[:,1]+len(G)==0)
            print(m,len(G),'chi min',min(a[:,0]-a[:,1]+len(G)),'zero',sum(ok),'min pinch',a[:,2].min(),'both',sum(ok&(a[:,2]==0)))
            for t,z in zip(turns,a):w.writerow([m,len(G),*t,*z])
        return 0.
    spatial.distances=read
    with open('portcheck.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m N r0 r1 r2 r3 V E pinch'.split())
        for m in (4,5,6,8,12):spatial.build(m,0)
