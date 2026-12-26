"""Exact legal square in Claude's representative 1, with a marked cell.
Assume one shared scalar per face. Preserve labels on the B side, update the
A ends using their new partners. No random sampling or mass term.
"""
from route_symmetry import M,en,swaps,ix,rot,switched
from beginning_audit import point,web,analyse
from size_kernel import edge_data
from itertools import product,combinations
from collections import Counter
import numpy as np
def step(s,m):
    D=switched(s,m)
    return {k:(D[k][0]-10,rot.index(D[k][1])) for k in s}
def arc(s,m):
    W=web(s);V,p,F,_=point(W);f=dict(zip(s,F));r=dict(zip(s,edge_data(W)[1]))
    a,b=m[:2],m[2:4]
    assert 0<len(r[a]&r[b])<6 and len(f[a]&f[b])==len(r[a]&r[b])+1
    for x in (a,b):assert len(r[x])==len(f[x])==6
def flips(s,m):
    a,p,c,q,i,j=m;u=step(s,m)
    def undo(a,p):
        t=s[a,p][1]
        return [v for v in rot if v[p]==rot[t][p]].index(rot[t])
    inv=a,p,c,q,undo(a,p),undo(c,q)
    assert step(u,inv)==s
    arc(s,m);arc(u,inv)
    return u
def run():
    s=M[en]
    f=(1,2,7,2,1,2);g=(1,3,7,1,0,1)
    assert {m for m,d in swaps[en] if ix[d]==3}>={f,g}
    s1=flips(s,f);s2=flips(s,g);s3=flips(s1,g)
    assert s3==flips(s2,f)
    quad=[s,s1,s2,s3]
    rings=[]
    for S in quad:
        a=analyse(web(S),sphere=True)
        assert a[-2:]==(0,0)
        rings.append(sum(a[1].values()))
    print('f,g',f,g,'rings [start,f,g,fg]',rings)
    def label(v,m):
        a,b=m[:2],m[2:4]
        w=dict(v);w[a],w[b]=v[b],v[a]
        return w
    def records(S,v):
        D=[{} for _ in range(20)]
        for (a,p),(b,u) in S.items():
            D[a][p]=D[10+b][rot[u][p]]=v[a,p]
        return [tuple(x[k] for k in range(4)) for x in D]
    # Construct examples with and without intermediate collisions, same geometry.
    colors=set(range(-3,4));order=sorted(s)
    # Explicit active and spectator labels on the two common cells.
    seen=set()
    for u in product(range(-3,4),repeat=4):
        if len(set(u))<4:continue
        # Row 1 contains the two old values -1 and 0 on ports 2 and 3.
        v={(1,k):j for k,j in enumerate((-3,-2,-1,0))}
        v.update({(7,k):j for k,j in enumerate(u)})
        vs=[v,label(v,f),label(v,g),label(label(v,f),g)]
        flags=tuple(all(len({w[i,p] for p in range(4)})==4 for i in (1,7)) for w in vs)
        if not flags[3] or flags in seen:continue
        used=[set() for _ in range(20)]
        ok=True
        for k,x in v.items():
            a,b=k[0],s[k][0]+10
            if x in used[b]:ok=False
            used[a].add(x);used[b].add(x)
        if not ok:continue
        for k in order:
            if k in v:continue
            a,b=k[0],s[k][0]+10
            x=min(colors-used[a]-used[b])
            v[k]=x;used[a].add(x);used[b].add(x)
        vs=[v,label(v,f),label(v,g),label(label(v,f),g)]
        assert vs[3]==label(label(v,g),f)
        R=[records(S,w) for S,w in zip(quad,vs)]
        assert all(r[10:]==R[0][10:] for r in R)
        assert flags==tuple(all(len(set(w))==4 for w in r) for r in R)
        marked=13
        assert all(r[marked]==R[0][marked] for r in R)
        seen.add(flags)
        # Only legal vertices. On them each switch is an involution:
        # swap when the other state is legal, and wait otherwise.
        keep=[i for i,valid in enumerate(flags) if valid]
        def gate(bit):
            return np.eye(len(keep))[:,[keep.index(i^bit) if flags[i^bit] else keep.index(i) for i in keep]]
        F,G=gate(1),gate(2)
        for H in (F,G):assert np.array_equal(H@H,np.eye(len(keep))) and np.array_equal(H,H.T)
        a,b=((G@F)[:,0].argmax(),(F@G)[:,0].argmax())
        print('availability [start,f,g,fg]',flags,'marked 13',R[0][13],
              'ending ring counts',rings[keep[a]],rings[keep[b]],
              'commutator norm on start',np.linalg.norm((G@F-F@G)[:,0]))
        print('common cells 1 and 7',[(r[1],r[7]) for r in R])
        if flags==(True,False,False,True):
            print('complete witness, A-side cell rows',R[0][:10])
            assert (rings[keep[a]],rings[keep[b]])==(54,54)
    print('number of observed cases',len(seen))
def check_order():
    s=M[en]
    examples=Counter()
    def ends(m):return set(m[:4:2])|{10+s[k][0] for k in (m[:2],m[2:4])}
    def overlap(S,m):
        W=web(S);f=dict(zip(S,point(W)[2]));r=dict(zip(S,edge_data(W)[1]))
        a,b=m[:2],m[2:4];return len(f[a]&f[b]),len(r[a]&r[b])
    def allow(S,m):
        a,b=overlap(S,m)
        if not (0<b<6 and a==b+1):return False
        Y=step(S,m)
        a,b=overlap(Y,m)
        if not (0<b<6 and a==b+1):return False
        assert flips(S,m)==Y
        assert analyse(web(Y),sphere=True)[-2:]==(0,0)
        return True
    for (f,j),(g,k) in combinations(swaps[en],2):
        X=flips(s,f);Y=flips(s,g)
        assert step(X,g)==step(Y,f)
        examples[len(ends(f)&ends(g)),int(allow(X,g))+int(allow(Y,f))]+=1
    print('pairs by common cells, allowed orders',examples)
    f=(1,0,7,3,2,0);g=(1,2,7,2,1,2)
    X=flips(s,f);Y=flips(s,g);Z=flips(X,g)
    assert Z==step(Y,f) and not allow(Y,f)
    print('order witness',f,g,'old and new point/edge overlaps after first switch')
    print('g after f',overlap(X,g),overlap(Z,g),'f after g',overlap(Y,f),overlap(Z,f))
    # Face-clock values anchored on the A ports, using A^T as in solve3.py.
    def share(S,m):
        faces=dict(zip(S,point(web(S))[2]))
        return np.array([sum(len(faces[k]&faces[j]) for j in (m[:2],m[2:4])) for k in sorted(s)])
    i=sorted(s).index(f[:2]);j=sorted(s).index(g[:2])
    a=share(s,f);b=share(X,g)
    print('clock columns f@start,g@X',a[[i,j]],b[[i,j]],'oriented area',a[i]*b[j]-a[j]*b[i])
    print('edge forward vs reverse on active clock',a[i],share(X,f)[i],b[j],share(Z,g)[j])
    print('nonproportional forward/reverse weight on first edge',np.linalg.matrix_rank([a,share(X,f)]))
    assert a[i]*b[j]!=a[j]*b[i]
    # Freeze all four end labels of each cut. Both pairs pass equality.
    c={f[:2]:0,f[2:4]:0,g[:2]:1,g[2:4]:1}
    used=[set() for _ in range(20)]
    for k,v in c.items():
        used[k[0]].add(v);used[10+s[k][0]].add(v)
    for k in sorted(s):
        if k in c:continue
        a,b=k[0],10+s[k][0]
        v=min(set(range(-3,4))-used[a]-used[b])
        c[k]=v;used[a].add(v);used[b].add(v)
    def rec(S):
        d={}
        for (i,p),(b,h) in S.items():
            d[i,p]=d[10+b,rot[h][p]]=c[i,p]
        return [tuple(d[a,p] for p in range(4)) for a in range(20)]
    assert all(rec(S)==rec(s) for S in (X,Y,Z))
    assert all(len(set(r))==4 for r in rec(s))
    print('all frozen A-side labels',rec(s)[:10])
    rings=[sum(analyse(web(S),sphere=True)[1].values()) for S in (s,X,Y,Z)]
    print('ring counts [start,f,g,both]',rings)
    assert rings==[54,52,50,48]
    # On this four-web square the gates are involutions. f has no Y-Z edge.
    F=np.eye(4)[:,[1,0,2,3]];G=np.eye(4)[:,[2,3,0,1]]
    L=np.diag(rings);Id=np.eye(4)
    assert np.array_equal(F@F,Id) and np.array_equal(G@G,Id)
    C=(Id-G)@(Id-F)-(Id-F)@(Id-G)
    print('order residual on start',C[:,0].tolist(),'[ring count,commutator] norm',np.linalg.norm(L@C-C@L))
    assert not np.array_equal(L@C,C@L)
if __name__=='__main__':run();check_order()
