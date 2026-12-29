"""Post hoc feasibility only. No proposals enter the chains."""
from validate import *
def key(v):return tuple(sorted(v))
def read(stem):
    K=set();L={};W={}
    for r,j in zip(np.loadtxt(stem+'.txt',dtype=int).tolist(),np.loadtxt(stem+'.wind',dtype=int).tolist()):
        p=r[:5];K.add(key(p));t=dict(zip(p,[0]+j))
        for (i,k),v in zip(C(p,2),r[5:]):
            L[i,k]=v;L[k,i]=-v;W[i,k]=t[k]-t[i];W[k,i]=-W[i,k]
    return K,L,W
def moves(K,L):
    stars=defaultdict(set)
    for s in K:
        for size in (2,3):
            for h in C(s,size):
                if all(not L[e] for e in C(h,2)):stars[h].add(s)
    for h,A in sorted(stars.items()):
        if len(A)!=(4 if len(h)==3 else 6):continue
        v=set.union(*map(set,A))-set(h)
        z=key(i for i in v if not L[h[0],i]);p=v-set(z)
        if len(z)!=5-len(h) or len(p)!=2 or z in stars:continue
        if len(z)==2 and z in L:continue
        xy,abc=(z,h) if len(z)==2 else (h,z)
        if any(L[e] for e in C(abc,2)):continue
        if any(L[i,j] for i in xy for j in abc):continue
        if {L[i,h[0]] for i in p}!={-1,1}:continue
        if any(L[i,j]!=L[i,h[0]] for i in p for j in xy+abc):continue
        four={key(abc+(i,j)) for i in p for j in xy}
        six={key(xy+(i,)+b) for i in p for b in C(abc,2)}
        a,b=(four,six) if len(h)==3 else (six,four)
        if A==a and not K&b:yield a,b,xy,abc
def apply(K,L,W,m):
    a,b,(x,y),abc=m
    out=K-a|b;d=L.copy();w=W.copy()
    if len(a)==4:
        d[x,y]=d[y,x]=0
        w[x,y]=W[x,abc[0]]+W[abc[0],y];w[y,x]=-w[x,y]
    else:
        for e in [(x,y),(y,x)]:del d[e];del w[e]
    return out,d,w
def period(W):
    adj=defaultdict(list)
    for (x,y),w in W.items():adj[x].append((y,w))
    best=11
    for x in adj:
        seen={(x,0)};q=deque([(x,0,0)])
        while q:
            u,z,d=q.popleft()
            if d+1>=best:break
            for v,w in adj[u]:
                if (v,z+w) in seen:continue
                seen.add((v,z+w))
                if v==x and abs(z+w)==1:best=d+1;break
                q.append((v,z+w,d+1))
    return best
def audit(stem):
    K,L,W=read(stem)
    a=list(moves(K,L)); row=dict(stem=stem)
    for n in (4,6):
        ms=[m for m in a if len(m[0])==n]
        row['patterns'+str(n)]=len(ms);row['probed'+str(n)]=min(len(ms),2)
        passed=0
        for m in (ms if len(ms)<=2 else [ms[0],ms[-1]]):
            k,l,w=apply(K,L,W,m)
            assert all(w[i,j]+w[j,h]==w[i,h] for s in m[1] for i,j,h in C(s,3))
            rev=(m[1],m[0],*m[2:])
            assert rev in list(moves(k,l)) and apply(k,l,w,rev)==(K,L,W)
            T={e for e,v in l.items() if v and e[0]<e[1]}
            tag,sg=check(k,T)
            if tag=='ok' and len({sg[e]*l[e] for e in T})==1 and period(w)==10:passed+=1
        row['passed'+str(n)]=passed
    print(row,flush=True);return row
if __name__=='__main__':
    save('trade_checks.csv',[audit(f'u{t}_{s}_{n}_0_{n}') for t,n in [(512,6000),(1024,4000),(2048,1200)] for s in names])
