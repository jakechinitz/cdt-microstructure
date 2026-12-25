"""Independent port transport and quotient checks for joins and switches. No producer run."""
from route_symmetry import adj,inv,mul,switched,rot,aut
from beginning_audit import M,swaps,web,L,en,B,up,ix,autos,point,analyse
from geometry import bond,quotient,F,DS,eliminate
from size_kernel import edge_data
from itertools import combinations,product
from collections import Counter,defaultdict
from functools import lru_cache
assert __debug__
def port(H,K,X,Y):
    # H: A->B K:C->D X:A->D Y:C->B
    return mul(inv(H),mul(Y,mul(inv(K),X)))
def flat4(D,E,a,b):
    return port(D[a][1],D[b][1],E[a][1],E[b][1])==rot[0]
def webD(D):
    N=len(D)//8
    return [bond(a,r,b,g) for (a,r),(b,g) in D.items() if a<N]
def classify(w):
    V,E,G,ports=quotient(w)
    n=len(w)//2
    if any(len({V((a,j)) for j in range(10)})<10 for a in range(n)):return 'pinch'
    tree=DS();gens=set()
    for k,(a,r,b,s,t) in enumerate(w,1):
        if not tree.join(a,b):gens.add(k)
    if len(gens)!=n+1:return 'split'
    words=[];seen=set()
    for u in G:
        if u in seen:continue
        x=u;w0=[];k=0
        while x not in seen:
            seen.add(x);k,x=next((j,y) for j,y in G[x] if j!=-k)
            if abs(k) in gens:w0.append(k)
        assert x==u
        words.append(w0)
    if len(words)-n!=len({V((a,j)) for a in range(n) for j in range(10)}):return 'link'
    piv={}
    for w0 in words:
        r=0
        for j in w0:r^=1<<abs(j)
        while r:
            b=r.bit_length()
            if b not in piv:piv[b]=r;break
            r^=piv[b]
    if len(piv)<len(gens):return 'H1mod2'
    rest=eliminate(gens,words)
    if rest[0]:return 'unresolved'
    try:analyse(w,sphere=True)
    except AssertionError:return 'link check'
    return 'sphere'
def incidence(w):
    V,q,f,_=point(w);F0=dict(zip([a[:2] for a in w],f))
    E0=dict(zip([a[:2] for a in w],edge_data(w)[1]))
    return F0,E0
def meet(P,a,b):
    f,e=P
    return len(f[a]&f[b]),len(e[a]&e[b])
def moves(s):
    D=adj(s)
    for a,b in combinations(sorted(s),2):
        if a[0]==b[0]:continue
        j,H=D[a];v,K=D[b]
        if v==j or any(D[a[0],r][0]==v or D[b[0],r][0]==j for r in range(4)):continue
        for x,y in product(range(3),repeat=2):
            m=(*a,*b,x,y)
            E=switched(s,m)
            yield a,b,E,flat4(D,E,a,b)
def key(E,a,b):return frozenset(((a,E[a]),(b,E[b])))
def run():
    counts=Counter();far=Counter();problems=Counter();allout=Counter();pairs=Counter();example=None
    for c,s in M.items():
        D=adj(s);W=web(s);src=incidence(W);n=len(edge_data(W)[0])
        orig={key(switched(s,m),m[:2],m[2:4]) for m,d in swaps[c]}
        ok=[]
        for a,b,E,h in moves(s):
            old=key(E,a,b) in orig
            w=webD(E);st=classify(w);allout[st]+=1
            assert not old or st=='sphere'
            if st!='sphere':continue
            out=incidence(w);p,q=meet(src,a,b),meet(out,a,b)
            counts[old,h,p,q]+=1
            ok.append((a,b,E,h,old,src[0][a]|src[0][b],p,q,len(edge_data(w)[0])-n))
        assert sum(t[4] for t in ok)==len(orig)
        for (a,b,E,h,o,P,p,q,x),(i,j,Z,k,r,Q,u,v,y) in combinations(ok,2):
            if P&Q:continue
            Y=E|{w:t for w,t in Z.items() if D[w]!=t}
            assert len([w for w in D if Y[w]!=D[w]])==8
            st=classify(webD(Y)) if all(len({Y[t,f][0] for f in range(4)})==4 for t in range(20)) else 'duplicate'
            far[int(o)+r,int(h)+k,st]+=1
            n0=len(edge_data(webD(Y))[0]) if st=='sphere' else None
            if st!='sphere' or abs(n0-n-x)==6 or abs(n0-n-y)==6:
                problems[p,q,u,v,x,y,st]+=1
                if not example:example=(ix[c],a,b,i,j,x,y,st)
            pairs[x,y]+=1
        print('class',ix[c],len(orig),len(ok),flush=True)
    print('endpoint checks',allout)
    print('single switches (old, identity twist, before and after intersection (points,edges))',counts)
    print('far (number old, number with identity twist, joint endpoint)',far)
    print('breaks',sum(problems.values()),'example',example,'types',problems)
if __name__=='__main__':run()
