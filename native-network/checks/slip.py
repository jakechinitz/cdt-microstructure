import numpy as np, itertools as it
from collections import deque
from fractions import Fraction
from math import factorial
def norm(s):                          # simplex (tuple of points) up to translation
    s=sorted(s);b=s[0];return tuple(tuple(x-y for x,y in zip(p,b)) for p in s)
def kuhn(A):
    A=np.array(A);o=set()
    for p in it.permutations(range(4)):
        v=[np.zeros(4,int)]
        for a in p:v.append(v[-1]+A[:,a])
        o.add(norm([tuple(int(t) for t in x) for x in v]))
    return frozenset(o)
vol=lambda s:abs(round(np.linalg.det(np.array(s[1:],float)-np.array(s[0],float))))
def dep(P):                           # affine dependence of 6 points
    M=np.vstack([np.array(P,float).T,np.ones(len(P))]);u=np.linalg.svd(M)[2][-1];u=u/max(abs(u));return np.where(abs(u)<1e-9,0,u)
def around(T,v0=(0,0,0,0)):           # every simplex that contains the origin
    return [tuple(tuple(a-b for a,b in zip(p,q)) for p in s) for s in T for q in s]
def flips(T):
    S=around(T);full=set(frozenset(s) for s in S);fac={}
    out={}
    def has(s):return norm(tuple(s)) in T
    for s in T:                       # neighbours across each face
        for q in s:
            f=[p for p in s if p!=q];b=f[0]
            for c in S:
                cc=[tuple(x+y for x,y in zip(p,b)) for p in c]
                if set(f)<=set(cc):
                    n=[p for p in cc if p not in f][0]
                    if n!=q:
                        P=list(s)+[n];u=dep(P);k=P.index(q);u=u*np.sign(u[k]);plus=frozenset(P[i] for i in range(6) if u[i]>0);minus=frozenset(P[i] for i in range(6) if u[i]<0)
                        base=min(plus|minus);tr=lambda F:frozenset(tuple(x-y for x,y in zip(p,base)) for p in F);out.setdefault((tr(plus),tr(minus)),0)
    res=[]
    for plus,minus in out:            # now present: Z minus one point of plus. need all of them, with one common link
        Z=plus|minus;links=[]
        for z in plus:
            c=Z-{z};b=min(c);L=set()
            for s in S:
                ss=frozenset(tuple(x+y for x,y in zip(p,b)) for p in s)
                if c<=ss:L.add(ss-c)
            links.append(frozenset(L))
        if not links or any(l!=links[0] for l in links) or not links[0]:continue
        old=[l|(Z-{z}) for z in plus for l in links[0]];new=[l|(Z-{z}) for z in minus for l in links[0]]
        no=[norm(tuple(x)) for x in old];nn=[norm(tuple(x)) for x in new]
        res.append((plus,minus,len(old),len(new),no,nn,len(set(no))==len(no) and len(set(nn))==len(nn)))
    return res
def edges(T):return {min(tuple(b-a for a,b in zip(p,q)),tuple(a-b for a,b in zip(p,q))) for s in T for p,q in it.combinations(s,2)}
I4=np.eye(4,dtype=int)
def slipA(b,plus,minus=()):
    A=I4.copy();
    for a in plus:A[a,b]+=1
    for c in minus:A[c,b]-=1
    return A
if __name__=='__main__':
    K0=kuhn(I4);F=flips(K0);print('1. flips on the regular web, per event:',len(F))
    for plus,minus,o,n,no,nn,ok in F[:20]:print('   corners',len(plus),'+',len(minus),' pieces',o,'->',n,' translates do not overlap:',ok,'  edge out',sorted(minus) if len(minus)==2 else '',' edge in',sorted(plus) if len(plus)==2 else '')
    one={kuhn(slipA(b,(a,))):('slip',b,a) for b in range(4) for a in range(4) if a!=b}
    two={kuhn(slipA(b,(a,),(c,))):('tick',b,a,c) for b in range(4) for a in range(4) for c in range(4) if len({a,b,c})==3}
    print('   different webs: one-link slips',len(one),' tick-keeping slips',len(two),' same as the start:',K0 in one,K0 in two)
    dist={K0:0};par={K0:None};Q=deque([K0]);found={};stat={}
    import time;t0=time.time()
    while Q and time.time()-t0<400:
        T=Q.popleft()
        if T in one and one[T] not in found:found[one[T]]=dist[T]
        if T in two and two[T] not in found:found[two[T]]=dist[T]
        if len([k for k in found if k[0]=='tick'])==24:break
        for plus,minus,o,n,no,nn,ok in flips(T):
            if not ok:stat['overlap']=stat.get('overlap',0)+1;continue
            N=(T-set(no))|set(nn);N=frozenset(N)
            assert sum(vol(s) for s in N)==24
            stat[(len(plus),len(minus),o,n)]=stat.get((len(plus),len(minus),o,n),0)+1
            if N not in dist:dist[N]=dist[T]+1;par[N]=(T,plus,minus,o,n);Q.append(N)
    cnt={}
    for d_ in dist.values():cnt[d_]=cnt.get(d_,0)+1
    print('   webs reached by number of flips per event',cnt,' kinds of flip met',stat)
    for kind in ('slip','tick'):
        v=[x for k,x in found.items() if k[0]==kind];print('2/3.',kind,'found',len(v),'flips per event',sorted(v))
    for tg in (one,two):
        T=[t for t in tg if t in dist]
        if T:
            T=min(T,key=lambda t:dist[t]);print('   path to',tg[T]);path=[]
            while par[T]:path.append(par[T][1:]);T=par[T][0]
            for plus,minus,o,n in path[::-1]:print('      pieces %d -> %d, corners %d+%d'%(o,n,len(plus),len(minus)),' out',sorted(minus),' in',sorted(plus))
