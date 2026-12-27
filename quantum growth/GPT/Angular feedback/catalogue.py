"""Connected simplicial 3-spheres at fixed vertex count. No labelled multiplicity in weights."""
import numpy as np,csv,time,sys
from numba import njit
from itertools import combinations
from pathlib import Path
@njit
def bitindex(i):
    z=0
    while i>1:i>>=1;z+=1
    return z
@njit
def canon(a,t,n,idx,co):
    # Each vertex signature is its incident edge order histogram. Refine ties by
    # the edge orders to the vertices already individualized, then branch on ALL ties.
    d=np.zeros((n,n),np.int64)
    v=np.empty(4,np.int64)
    for r in range(t):
        x=int(a[r])
        for i in range(4):
            v[i]=co[x,i]
            for j in range(i):
                d[v[i],v[j]]+=1;d[v[j],v[i]]+=1
    colors=np.zeros(n,np.int64)
    for i in range(n):
        for j in range(n):
            if i!=j:colors[i]+=1<<(4*d[i,j])
    order=np.zeros(n,np.int64)
    for i in range(n):
        for j in range(n):order[i]+=colors[j]<colors[i]
    candidates=np.full(n,-1,np.int64)
    used=0;dep=0
    choice=np.empty(n,np.int64)
    bits=np.empty(n,np.int64)
    key=np.zeros(4,np.uint64)
    best=np.zeros(4,np.uint64)
    while dep>=0:
        if dep==n:
            key[:]=0
            for r in range(t):
                x=a[r];z=bits[co[x,0]]|bits[co[x,1]]|bits[co[x,2]]|bits[co[x,3]]
                q=idx[z];key[q//64]|=np.uint64(1)<<np.uint64(q%64)
            for j in range(4):
                if key[j]!=best[j]:
                    if key[j]>best[j]:best[:]=key
                    break
            dep-=1;used^=1<<choice[dep];continue
        if candidates[dep]==-1:
            cmin=1<<60;s=0
            for i in range(n):
                if used&(1<<i):continue
                val=order[i]
                for j in range(dep): val=val*16+d[i,choice[j]]
                if val<cmin:cmin=val;s=0
                if val==cmin:s|=1<<i
            candidates[dep]=s
        if candidates[dep]==0:
            candidates[dep]=-1;dep-=1
            if dep>=0:used^=1<<choice[dep]
        else:
            x=candidates[dep];b=x&-x;i=bitindex(b)
            choice[dep]=i;bits[i]=1<<dep;candidates[dep]^=b;used|=b;dep+=1
    return best[0],best[1],best[2],best[3]
@njit
def bfs(start,n,idx,co,cap):
    t0=len(start)
    nodes=np.zeros((cap,36),np.int32);nodes[0,:t0]=start
    sizes=np.zeros(cap,np.int32);sizes[0]=t0
    ptr=np.zeros(cap+1,np.int64)
    hops=np.empty(cap*48,np.int32)
    source=np.zeros(1024,np.int32)
    degree=np.zeros(1024,np.int32)
    star=np.zeros(1024,np.int32)
    key=canon(start,t0,n,idx,co)
    ids={key:0}
    i=0;count=1;edges=0
    b=np.zeros(36,np.int32)
    while i<count:
        a=nodes[i];t=sizes[i]
        source[:]=0;degree[:]=0;star[:]=0
        for k in range(t):
            x=a[k]
            for l in range(4):
                u=1<<co[x,l]
                source[x^u]+=u
                for j in range(l):
                    y=u|(1<<co[x,j]);degree[y]+=1;star[y]|=x^y
        for k in range(t):
            x=a[k]
            for l in range(4):
                v=1<<co[x,l]
                for j in range(-1,l):
                    if j==-1:
                        old=x^v;new=source[old]
                        if (new^v)<v or degree[new]!=0:continue
                        nt=t+1
                    else:
                        old=v|(1<<co[x,j])
                        if degree[old]!=3:continue
                        new=star[old]
                        if source[new]!=0 or (new^(x^old))!=(new&-new):continue
                        nt=t-1
                    off=0
                    for m in range(t):
                        if a[m]&old!=old:b[off]=a[m];off+=1
                    temp=old
                    while temp:
                        bit=temp&-temp;temp^=bit
                        b[off]=(old^bit)|new;off+=1
                    assert off==nt
                    code=canon(b,nt,n,idx,co)
                    target=ids.get(code,-1)
                    if target<0:
                        assert count<cap
                        target=count;ids[code]=count
                        nodes[count,:nt]=b[:nt];sizes[count]=nt;count+=1
                    assert edges<len(hops)
                    hops[edges]=target;edges+=1
        ptr[i+1]=edges;i+=1
    return nodes[:count].copy(),sizes[:count].copy(),ptr[:count+1].copy(),hops[:edges].copy()
def tables(n):
    idx=np.full(1024,-1,np.int32);co=np.zeros((1024,4),np.int32)
    for q,t in enumerate(combinations(range(n),4)):
        x=sum(1<<i for i in t);idx[x]=q;co[x]=t
    return idx,co
def startmesh(n):
    M=[sum(1<<i for i in c) for c in combinations(range(5),4)]
    for j in range(5,n):
        x=M.pop()
        M.extend((x^(1<<k))|(1<<j) for k in range(j) if x&(1<<k))
    return np.array(M,dtype=np.int32)
def run(n):
    idx,co=tables(n)
    t=time.time();X,T,ptr,hops=bfs(startmesh(n),n,idx,co,{7:50,8:500,9:3000,10:300000}[n])
    print(n,len(T),len(hops),min(T),max(T),'seconds',time.time()-t,flush=True)
    with open('spheres'+str(n)+'.npz','xb') as f:np.savez_compressed(f,X=X,T=T,ptr=ptr,hops=hops)
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):run(n)
