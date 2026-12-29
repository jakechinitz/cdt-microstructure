"""Build S3 x S1 as an explicit simplicial product. No inputs except integers."""
import itertools as it, random, hashlib,json,sys,ctypes
from collections import Counter,defaultdict
from pathlib import Path
ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
def faces(s):
    for i in range(len(s)):yield s[:i]+s[i+1:]
def mesh(dims,r):
    coords=list(it.product(*(range(l+1) for l in dims)))
    assert all(any(x in (0,l) for x,l in zip(p,dims)) for p in coords)
    ind={p:i for i,p in enumerate(coords)}
    t=[]
    for normal in range(4):
        axes=[i for i in range(4) if i!=normal]
        for origin in it.product(*[(0,l) if k==normal else range(l) for k,l in enumerate(dims)]):
            for seq in it.permutations(axes):
                p=list(origin);w=[ind[origin]]
                for k in seq:
                    p[k]+=1;w.append(ind[tuple(p)])
                t.append(tuple(sorted(w)))
    n=len(coords)
    while (304-len(t))%3:
        degree=Counter(e for q in t for e in it.combinations(q,2))
        a,b=r.choice(sorted(e for e,count in degree.items() if count==4))
        old=t;t=[]
        for q in old:
            if a in q and b in q:
                for y in (a,b):t.append(tuple(sorted((set(q)-{y})|{n})))
            else:t.append(q)
        n+=1
    assert 0<=(304-len(t))//3<=len(t)
    split=set(r.sample(t,(304-len(t))//3))
    out=[]
    for q in t:
        if q in split:
            out.extend(a+(n,) for a in faces(q));n+=1
        else:out.append(q)
    assert len(set(out))==len(out)==304
    assert set(Counter(a for q in out for a in faces(q)).values())=={2}
    return n,out
def make(seed,dims=(1,2,2,2),K=80):
    r=random.Random(seed);n,t=mesh(dims,r)
    ids=list(range(1_000_000_000_000+seed*100000,1_000_000_000_000+seed*100000+K*(n+32)))
    r.shuffle(ids)
    vid=lambda j,i:ids[(j%K)*(n+32)+i]
    vt={vid(j,i):j for j in range(K) for i in range(n+32)}
    splits=[{q:vid(j,n+k) for k,q in enumerate(r.sample(t,32))} for j in range(K)]
    P={};roles=Counter();profile=[0]*K
    def add(S):
        s=tuple(sorted(S))
        assert len(set(s))==5
        P[len(P)]=s
        a=Counter(vt[i] for i in s);assert len(a)==2
        tm,m=a.most_common(1)[0];roles[m]+=1
        if m==4:profile[tm]+=1
    for j in range(K):
        rank=list(range(n));r.shuffle(rank)
        for q in t:
            ordq=sorted(q,key=rank.__getitem__)
            for k in range(4):
                lo=tuple(vid(j,i) for i in ordq[:k+1])
                hi=tuple(vid(j+1,i) for i in ordq[k:])
                if k==0 and q in splits[(j+1)%K]:
                    for f in faces(hi):add(lo+f+(splits[(j+1)%K][q],))
                elif k==3 and q in splits[j]:
                    for f in faces(lo):add(f+hi+(splits[j][q],))
                else:add(lo+hi)
    assert len(set(P.values()))==len(P)
    assert profile==[800]*K and roles[3]==608*K
    pending={};nbr={p:[-1]*5 for p in P}
    for p,S in P.items():
        for i,f in enumerate(faces(S)):
            if f in pending:
                q,k=pending.pop(f);nbr[p][i]=q;nbr[q][k]=p
            else:pending[f]=(p,i)
    assert not pending and all(len(set(a))==5 and -1 not in a for a in nbr.values())
    M=Counter(x for s in P.values() for x in s)
    assert len(M)==len(vt)
    return dict(K=K,vtime=vt,pent=P,nbr=nbr,next_pid=len(P),next_vid=max(ids)+1,
        meta=dict(sweep=0,source='S3 product, fresh construction',dims=dims,seed=seed)),dict(vertices=len(vt),N41=roles[4],N32=roles[3],peak=max(M.values()),volume=profile)
if __name__=='__main__':
    for seed,dims in [(8171,(1,2,2,2)),(3299,(1,1,2,3))]:
        d,stats=make(seed,dims)
        p=Path(f'fresh{seed}.json')
        raw=json.dumps(d).encode()
        stats['sha256']=hashlib.sha256(raw).hexdigest()
        if p.exists():assert raw==p.read_bytes()
        else:
            with p.open('xb') as f:f.write(raw)
        print(seed,stats['vertices'],stats['N41'],stats['N32'],stats['peak'],stats['sha256'],flush=True)
        del d,raw
