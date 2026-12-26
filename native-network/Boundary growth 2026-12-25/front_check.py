"""Independent four-family local copying audit. nopython arrays and guardrails for short runs."""
import numpy as np, numba as nb, csv, sys
from time import monotonic
@nb.njit
def levels(e,n,lev,q,deg):
    deg[:n]=0;lev[:n]=0
    for i in range(n):
        for j in range(4):
            v=e[i,j]
            if v>=0:deg[v]+=1
    end=0
    for i in range(n):
        if deg[i]==0:q[end]=i;end+=1
    for i in range(n):
        assert i<end
        u=q[i]
        for j in range(4):
            v=e[u,j]
            if v>=0:
                deg[v]-=1
                if lev[v]<=lev[u]:lev[v]=lev[u]+1
                if deg[v]==0:q[end]=v;end+=1
    assert end==n
@nb.njit
def probe(L,T,b,seed,pad,cap):
    # A negative b requests one deterministic origin at tick 0.
    np.random.seed(seed);tt=T+pad;V=L**3;n=(tt+1)*V
    assert n<cap and tt<32000
    e=np.empty((cap,4),np.int32);label=np.full((cap,4),-1,np.int16)
    origin=np.full((cap,4),-1,np.int32);which=np.full(cap,-1,np.int32)
    lost=np.full((cap,4),-1,np.int32)
    timing=np.zeros(cap,np.int32)
    lev=np.empty(cap,np.int32);q=np.empty(cap,np.int32);mark=np.full(cap,-1,np.int32)
    deg=np.empty(cap,np.int8);flag=np.zeros(cap,np.int8)
    for i in range(n):
        t=i//V
        for k in range(4):
            d=L**k
            e[i,k]=-1 if t==tt else i+V+(0 if k==3 else (d if i//d%L<L-1 else d*(1-L)))
        if np.random.random()<b:flag[i]=1
    if b<0:flag[0]=1
    starts=np.zeros(tt+1,np.int64);stale=0
    while True:
        levels(e,n,lev,q,deg)
        # retain terminal stubs in ledger when target leaves buffer
        m=0
        for i in range(n):
            if lev[i]<=tt: mark[i]=m;m+=1
            else:mark[i]=-1
        for i in range(n):
            u=mark[i]
            if u<0:continue
            for j in range(4):
                w=e[i,j];e[u,j]=mark[w] if w>=0 else -1
                label[u,j]=label[i,j];origin[u,j]=origin[i,j];lost[u,j]=lost[i,j]
            which[u]=which[i]
            flag[u]=flag[i];lev[u]=lev[i]
        mark[:n]=-1;n=m
        births=np.where(flag[:n]>0)[0]
        if len(births)==0:break
        seq=births[np.argsort(lev[births])]
        stop=int(1.15*n)+2000
        for root in seq:
            if n>stop:break
            t=lev[root];bid=int(starts.sum());starts[t]+=1;flag[root]=0;which[root]=bid
            j0=np.random.randint(4)
            for j1 in range(4):
                j=(j1+j0)%4
                if e[root,j]<0:continue
                q[0]=root;mark[root]=n
                r=0;z=1
                while r<z:
                    u=q[r];r+=1
                    for k in range(4):
                        v=e[u,k]
                        if k!=j and v>=0 and mark[v]<0 and e[v,j]>=0:
                            mark[v]=n+z;q[z]=v;z+=1
                if n+z>cap:raise MemoryError("trial too large, no results")
                for a in range(z):
                    u=q[a];v=n+a
                    for k in range(4):
                        w=e[u,k]
                        e[v,k]=w if k==j else (mark[w] if w>=0 else -1)
                        label[v,k]=label[u,k];origin[v,k]=origin[u,k]
                        lost[v,k]=-1 if k==j else (bid if lost[u,k]<0 else lost[u,k])
                    which[v]=-1
                    label[u,j]=t;origin[u,j]=bid;e[u,j]=v
                    flag[v]=1 if np.random.random()<b else 0
                for v in range(n,n+z):
                    for k in range(4):
                        if k!=j and e[v,k]>=0:lost[e[v,k],k]=-1
                for a in range(z):mark[q[a]]=-1
                n+=z
    timing[:]=-1
    stats=np.zeros((T+1,13),np.int64);ages=np.zeros((T+1,T+2),np.int64)
    holes=np.zeros_like(ages)
    for i in range(n):
        if which[i]>=0:
            timing[which[i]]=lev[i]
            if lev[i]<=T:stats[lev[i],9]+=1
    deg[:n]=0;mark[:n]=0
    for i in range(n):
        t=lev[i]
        if t>T:continue
        stats[t,0]+=1
        for j in range(4):
            if lost[i,j]>=0:
                bt=timing[lost[i,j]]
                if bt<0 or bt>t:holes[t,T+1]+=1
                else:holes[t,t-bt]+=1
            for k in range(j):
                v=e[i,j];u=e[i,k]
                if v<0 or u<0 or e[v,k]<0 or e[u,j]<0: stats[t,12]+=1
                elif e[v,k]!=e[u,j]:stats[t,10]+=1
        for j in range(4):
            w=e[i,j];d=lev[w] if w>=0 else tt+1
            if w>=0:
                assert mark[w]&(1<<j)==0
                mark[w]|=1<<j;deg[w]+=1
            if d>t+1:stats[t,5]+=1
            a=-1 if origin[i,j]<0 else timing[origin[i,j]]
            if a>t:stats[t,11]+=1;a=-1
            for s in range(t,min(T+1,d)):
                stats[s,1]+=1
                if d>t+1:stats[s,3]+=1
                if w<0:stats[s,4]+=1
                if a<0:ages[s,T+1]+=1
                else:ages[s,s-a]+=1
    # Count actual crossing endpoints on each slice, each at most 4.
    for i in range(n):
        t=lev[i]
        if 0<t<=T:stats[t,2]+=4-deg[i]
    deg[:n]=0
    for i in range(n):
        t=lev[i]
        if t>T:continue
        last=t
        for j in range(4):
            w=e[i,j]
            if w<0:continue
            d=lev[w];last=max(last,d)
            if mark[w]>=0:mark[w]=-t-1
            elif t < -mark[w]-1:mark[w]=-t-1
            if t<=T:deg[w]+=1
        for s in range(t,min(last,T+1)):
            count=0
            for j in range(4):
                w=e[i,j]
                if w>=0 and lev[w]>s:count+=1
            stats[s,6]+=1
            if count==4:stats[s,7]+=1
    # future-side endpoints require their latest as well as earliest input
    q[:n]=-1
    for i in range(n):
        for j in range(4):
            w=e[i,j]
            if w>=0:q[w]=max(q[w],lev[i])
    for i in range(n):
        if mark[i]>=0:continue
        for s in range(-mark[i]-1,min(lev[i],T+1)):
            stats[s,6]+=1
            if deg[i]==4 and q[i]<=s:stats[s,7]+=1
    for t in range(T+1):
        stats[t,8]=starts[t]
        if t>0:assert stats[t,1]-stats[t-1,1]==stats[t,2]
        if t>0:assert holes[t].sum()==stats[t,2]
    return stats,ages,holes
def run(stem,tests,cap=3800000):
    with open(stem+'.csv','x',newline='') as f,open(stem+'_age.csv','x',newline='') as g:
        p=csv.writer(f);q=csv.writer(g)
        p.writerow('L T b seed pad t events links missing delayed_crossings stubs delayed_departures endpoints degree4 scheduled births broken invalid incomplete'.split())
        q.writerow('L T b seed pad t age count holes'.split())
        for test in tests:
            start=monotonic()
            try:a,c,holes=probe(*test,cap)
            except MemoryError:
                print('oversize',test,flush=True);continue
            for t,v in enumerate(a):
                p.writerow([*test,t,*v])
                for j in np.flatnonzero(c[t]+holes[t]):q.writerow([*test,t,j if j<len(a) else -1,c[t,j],holes[t,j]])
            f.flush();g.flush()
            L,T,b,s,pad=test
            z=a[-1];h=np.log(z[1]/a[T*2//3,1])/(3*(T-T*2//3))
            print(test,round(monotonic()-start,2),a[:,0].sum(),z[4],np.round([h,h/np.cbrt(b/2),4*z[0]/z[1],z[3]/z[1],z[7]/z[6]],4),flush=True)
if __name__=='__main__':
    import ast
    run(sys.argv[1],ast.literal_eval(sys.argv[2]))
