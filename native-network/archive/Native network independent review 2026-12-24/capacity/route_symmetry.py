"""Does a symmetry of a saved web fix a switch but exchange its endpoint assignments?
Full port-frame automorphisms, including global mirror and A/B exchange.
"""
from beginning_audit import M,ids,ix,swaps,rot,autos,en
from itertools import permutations
from collections import Counter
def inv(g):return tuple(g.index(x) for x in range(4))
def mul(g,h):return tuple(g[x] for x in h)
def adj(s):
    n=len(s)//4;D={}
    for (a,r),(b,k) in s.items():
        g=rot[k]
        D[a,r]=(n+b,g)
        D[n+b,g[r]]=(a,inv(g))
    assert len(D)==8*n
    return D
def aut(D,E=None):
    if E is None:E=D
    n=len(D)//4
    for b in range(n):
        for h in permutations(range(4)):
            p={0:(b,h)};seen={b};todo=[0]
            ok=True
            for i in todo:
                j,k=p[i]
                for r in range(4):
                    a,g=D[i,r];c,u=E[j,k[r]]
                    q=mul(u,mul(k,inv(g)))
                    if a in p:
                        if p[a]!=(c,q):ok=False;break
                    elif c in seen:ok=False;break
                    else:
                        p[a]=c,q;seen.add(c);todo.append(a)
                if not ok:break
            if ok:
                assert len(p)==n
                yield p
def switched(s,m):
    D=adj(s);a,r,c,t,i,j=m
    b,g=D[a,r];d,h=D[c,t]
    D[a,r]=(d,[u for u in rot if u[r]==h[t]][i])
    D[c,t]=(b,[u for u in rot if u[t]==g[r]][j])
    D[d,h[t]]=a,inv(D[a,r][1])
    D[b,g[r]]=c,inv(D[c,t][1])
    return D
def preserves(D,p):
    for (i,r),(a,g) in D.items():
        j,k=p[i];c,t=p[a]
        if D[j,k[r]]!=(c,mul(t,mul(g,inv(k)))):return False
    return True
def run():
    counts=Counter()
    for key,s in M.items():
        D=adj(s)
        group=list(aut(D))
        assert len(group)==autos[key],(key,len(group),autos[key])
        for m,z in swaps[key]:
            E=switched(s,m)
            G=[p for p in group if preserves(E,p)]
            a,r,c,t,*_=m
            quad=(a,D[a,r][0],c,D[c,t][0])
            assert len(set(quad))==4
            patterns=set(tuple(quad.index(p[x][0]) for x in quad) for p in G)
            assert patterns <= {(0,1,2,3),(1,0,3,2),(3,2,1,0),(2,3,0,1)}
            side=[p for p in G if p[0][0]>=len(s)//4]
            proper=[p for p in side if p[0][1] in rot]
            spatial=[p for p in G if (p[0][0]<len(s)//4)==(p[0][1] in rot)]
            assert bool(side)==bool(patterns & {(1,0,3,2),(3,2,1,0)})
            if key==en:
                print('joined ->',ix[z],m,'stabilizer',len(G),'actions in spatial orientation',sorted(tuple(quad.index(p[x][0]) for x in quad) for p in spatial),'exchange with even frame',len(proper))
                if ix[z]==3:
                    assert len(spatial)==len(G)==len(patterns)==4
                    for p in G:
                        assert all(p[j][0]==i and mul(p[j][1],k)==tuple(range(4)) for i,(j,k) in p.items())
            counts[bool(side),bool(proper)]+=1
    print('20-cell representative move instances (side exchange, with even frames)',counts)
if __name__=='__main__':run()
