"""Test a pre-move mod-two linking diagnostic for far switches in the saved spheres.
A filling by face chains and the push-off dual path require only cell incidence data.
"""
from same_switch import *
from geometry import DS
from itertools import groupby
def index(W):
    V,E,_,_=quotient(W)
    fe={};ep={};star=defaultdict(list);fc={};el={}
    for i,(a,r,b,t,l) in enumerate(W):
        f=a,r;fc[f]=(a,b);row=[]
        for j,x in enumerate(F[r]):
            v=V((a,x));u=V((a,F[r][j-1]))
            e=E((a,tuple(sorted((x,F[r][j-1])))))
            e=el.setdefault(e,len(el));row.append(e)
            assert ep.setdefault(e,{u,v})=={u,v}
            star[v].append((i,a,b))
        fe[f]=row
    basis={}
    for i,row in enumerate(fe.values()):
        x=sum(1<<e for e in row);y=1<<i
        while x:
            j=x.bit_length()
            if j not in basis:basis[j]=(x,y);break
            r,s=basis[j];x^=r;y^=s
    def fill(x):
        y=0
        while x:
            a,b=basis[x.bit_length()];x^=a;y^=b
        return y
    def cycles(a,b):
        tree=DS();adj=defaultdict(list);C=[]
        for e in sorted(set(fe[a])|set(fe[b])):
            v,w=ep[e]
            if tree.join(v,w):
                adj[v].append((w,e));adj[w].append((v,e))
            else:
                todo=[(v,1<<e)];seen={v}
                for u,p in todo:
                    if u==w:break
                    for l,h in adj[u]:
                        if l not in seen:seen.add(l);todo.append((l,p^(1<<h)))
                assert u==w
                C.append(p)
        return C
    def dual(s,v):
        # Cell potential in the vertex link. Offset arbitrary at each vertex.
        G=defaultdict(list)
        for i,a,b in star[v]:
            G[a].append((b,(s>>i)&1));G[b].append((a,(s>>i)&1))
        q=[next(iter(G))];p={q[0]:0}
        for a in q:
            for b,t in G[a]:
                if b not in p:p[b]=p[a]^t;q.append(b)
                assert p[b]==p[a]^t
        assert len(p)==len(G)
        return p
    def link(A,B):
        sets=cycles(*B);out=[]
        for x in cycles(*A):
            y=fill(x);co={}
            for f in B:
                for e in fe[f]:
                    v,w=ep[e];u,d=fc[f]
                    a,b=dual(y,v),dual(y,w)
                    bit=a[u]^b[u]
                    assert bit==a[d]^b[d] and co.setdefault(e,bit)==bit
            z=sum(1<<e for e in co if co[e])
            out.append(tuple((z&c).bit_count()%2 for c in sets))
        return out
    return link
def h1(w):
    V,E,G,ports=quotient(w)
    d=DS();n=len(w)//2
    for a,_,b,_,_ in w:d.join(a,b)
    assert len(set(d(j) for j in range(n)))==1
    rows={}
    for a,r,b,t,l in w:
        z={E((a,tuple(sorted((x,F[r][j-1]))))) for j,x in enumerate(F[r])}
        while z:
            p=max(z)
            if p not in rows:rows[p]=z;break
            z=z^rows[p]
    return len({E(k) for k in G})-len({V((i,j)) for i in range(n) for j in range(10)})+1-len(rows)
def rank(rows):
    piv={}
    for r in rows:
        z=sum(t<<i for i,t in enumerate(r))
        while z:
            p=z.bit_length()
            if p not in piv:piv[p]=z;break
            z^=piv[p]
    return len(piv)
def run():
    counts=Counter();cases=Counter();new=Counter();examples={}
    for c,s in M.items():
        W=web(s);D=adj(s);link=index(W);src=incidence(W)
        old={key(switched(s,m),m[:2],m[2:4]) for m,d in swaps[c]}
        ok=[]
        for a,b,E,h in moves(s):
            if not h:continue
            o=key(E,a,b) in old
            v,e=meet(src,a,b)
            if not o and (v-e<2 or e<2):continue
            if not o and classify(webD(E))!='sphere':continue
            ok.append(((a,b),{k:z for k,z in E.items() if z!=D[k]},src[0][a]|src[0][b],v-e,o))
            new[o,v-e]+=1
        for (A,X,p,x,o),(B0,Y,q,y,r) in combinations(ok,2):
            if p&q:continue
            z=link(A,B0);rev=link(B0,A)
            assert list(zip(*rev))==z
            assert len(z)==x+1 and len(rev)==y+1
            n=h1(webD(D|X|Y))
            t=rank(z)
            counts[t,n]+=1;cases[min(x,y),max(x,y),t,n]+=1
            if (t,n) not in examples:examples[t,n]=(ix[c],A,B0,z)
    print('all single (old, v-e)',new,'(link rank, H1 after pair)',counts)
    print('types by before v-e values,link,H1',cases)
    print('examples',examples)
if __name__=='__main__':run()
