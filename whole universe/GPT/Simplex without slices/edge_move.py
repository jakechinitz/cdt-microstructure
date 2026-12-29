"""Explicit time-edge stellar subdivision, inverse and diagnostics."""
from causal import *
import csv,math,json
from itertools import permutations
def refine(K,T,e,m=None):
    assert e in T
    if m is None:m=1+max(max(s) for s in K)
    assert not any(m in s for s in K)
    old={s for s in K if e in edges(s)}
    assert old
    new={tuple(sorted((set(s)-{v})|{m})) for s in old for v in e}
    assert len(new)==2*len(old)
    return (K-old)|new,(T-{e})|{edge(v,m) for v in e},m
def inverse(K,T,m):
    e=tuple(sorted(y for t in T if m in t for y in t if y!=m))
    if len(e)!=2 or any(e in edges(s) for s in K):raise ValueError('not a split')
    star={s for s in K if m in s}
    parent={tuple(sorted(set(s).union(e)-{m})) for s in star}
    if not parent or not all(len(s)==5 for s in parent):raise ValueError('bad link')
    J=(K-star)|parent;U={t for t in T if m not in t}|{e}
    if refine(J,U,e,m)[:2]!=(K,T):raise ValueError('fails inverse')
    return J,U
def observables(K,T):
    tag,d=check(K,T,1);assert tag=='ok',tag
    Chi=sum((-1)**i*len({f for s in K for f in pairs_of(s,i+1)}) for i in range(5))
    incident=Counter(v for s in K for v in s)
    tri=Counter(f for s in K for f in pairs_of(s,3))
    a=math.acos(1/4)
    lnW=math.fsum(math.log(2)*(1-k*a/(2*math.pi)) for k in tri.values())
    assert len(tri)==2*(len(incident)+len(K)-Chi)
    assert abs(lnW-math.log(2)*(2*len(incident)+(2-5*a/math.pi)*len(K)-2*Chi))<1.e-9
    return dict(N0=len(incident),N2=len(tri),N4=len(K),chi=Chi,curl=len(clock_defects(K,d)),max_star=max(incident.values()),max_triangle=max(tri.values()),lnW=lnW)
def run():
    with open('chain.csv','x',newline='') as out:
        for nt in [4,7]:
            K,T=seed(nt);saved=K,T;u,v=0,5;stack=[]
            for k in range(33):
                z=observables(K,T)
                if k in [0,1,2,4,8,16,32]:
                    row=dict(nt=nt,steps=k,**z)
                    if not out.tell():wr=csv.DictWriter(out,fieldnames=row);wr.writeheader()
                    wr.writerow(row);out.flush()
                    if nt==4:print(row,flush=True)
                if k==32:break
                J,U,m=refine(K,T,edge(u,v));stack.append(m)
                assert inverse(J,U,m)==(K,T)
                if k==0:
                    assert check(J,U,7)[0]=='type'
                    if nt==4:
                        with open('birth.json','x') as g:json.dump(dict(original=sorted(K),oldT=sorted(T),removed=sorted(K-J),inserted=sorted(J-K),newT=sorted(U)),g)
                K,T=J,U;u=m
            for m in reversed(stack):K,T=inverse(K,T,m)
            assert (K,T)==saved
    K,T=seed()
    cnt=Counter()
    for e in sorted(T):
        J,U,m=refine(K,T,e)
        tag,d=check(J,U)
        cnt[tag]+=1
        if tag=='ok':
            assert inverse(J,U,m)==(K,T)
            assert clock_defects(J,d)
    print('individual seed splits',cnt)
if __name__=='__main__':run()
