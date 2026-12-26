"""Marked flat -> nested pockets. Verify the inverse, face maps, and fermionic transport.
Run in this directory with python -B transition.py. No simulations or file writes.
"""
from geometry import I, P, F, rot, bond, flat, pocket, splice, analyse
from itertools import permutations
from collections import Counter
from fractions import Fraction as Q

assert __debug__
def G(e):
    a,r,b,s,T=e
    return next(g for g in rot if e==bond(a,r,b,g))
def describe(e):
    a,r,b,s,T=e
    return (a,r,b,s,''.join(map(str,G(e))))
def compose(g,h):return tuple(g[i] for i in h)
def inv(g):return tuple(g.index(i) for i in P)
def automorphisms():
    # A and B kept distinct. Propagate frame changes on K5,5 minus a matching.
    d={(a,b):e for e in pocket() for a,r,b,s,t in [e]}
    missing=[next(b for b in range(5,10) if (a,b) not in d) for a in range(5)]
    for p in permutations(range(5)):
        q=dict(enumerate(p))
        q.update({missing[i]:missing[p[i]] for i in range(5)})
        frame=[[None]*4 for i in range(10)]
        for a,r,b,s,t in d.values():
            _,u,_,v,_=d[q[a],q[b]]
            frame[a][r]=u; frame[b][s]=v
        frame=list(map(tuple,frame))
        if any(g not in rot for g in frame):continue
        if all(compose(frame[b],G(e))==compose(G(d[q[a],q[b]]),frame[a]) for (a,b),e in d.items()):
            yield q,frame

def marking():
    autos=list(automorphisms())
    assert len(autos)==60
    assert len({(q[0],q[5]) for q,f in autos})==20
    stab=[f for q,f in autos if q[0]==0 and q[5]==5]
    assert len(stab)==3
    print("Pocket automorphisms preserving A/B",len(autos),"cut orbit 20, stabilizer",len(stab))
    for i,e in enumerate(pocket()):
        c,u,d,v,k=e
        match=[t[-2:] for ok,t in splice(flat(),0,i) if ok]
        assert len(match)==3
        x,y=match[0]
        transports={(compose(f[d],G(x)),compose(G(y),inv(f[c]))) for q,f in autos if q[c]==c and q[d]==d}
        assert transports=={(G(a),G(b)) for a,b in match}
    print("For all 20 cuts the three compatible turns form a single orbit with exterior fixed.")

def insert(web,face):
    i=web.index(face)
    # Canonical choice for this example: Y is the old transport, X is K.
    K=pocket(len(web)//2)[0]
    trials=[b for ok,b in splice(web,i,0) if ok]
    assert len(trials)==3
    return next((b for b in trials if G(b[-1])==G(face) and G(b[-2])==G(K)),trials[0])

def remove(web,base):
    # Recognize this labelled copy, independent of edge list order.
    cells=set(range(base,base+10))
    interior={e for e in web if e[0] in cells and e[2] in cells}
    assert interior==set(pocket(base)[1:])
    cut=[e for e in web if (e[0] in cells)!=(e[2] in cells)]
    assert len(cut)==2
    x=next(e for e in cut if e[2] in cells)
    y=next(e for e in cut if e[0] in cells)
    K=pocket(base)[0]
    assert (x[2:4],y[:2])==(K[2:4],K[:2])
    g=compose(G(y),compose(inv(G(K)),G(x)))
    old=bond(x[0],x[1],y[2],g)
    assert old[3]==y[3] and old[4]==tuple(y[4][K[4].index(z)] for z in x[4])
    back=[e for e in web if e not in interior and e not in cut]+[old]
    assert analyse(back)[3:]==(0,0)
    return back

def geometry():
    b=flat()
    chain=[b]
    for n in range(3):
        v,h,l,p,c=analyse(b)
        N=128+10*n
        assert len(b)==2*N and v==128+14*n and not p and not c and l=={4:v}
        assert sum(h.values())==256+24*n
        print("n, cells, events, shared faces, V, E, lengths",n,N,N//2,len(b),v,sum(h.values()),h)
        if n==2:break
        old=b[0] if n==0 else b[-1]
        b=insert(b,old)
        chain.append(b)
        print("cut",describe(old),"new banks",*[describe(x) for x in b[-2:]])
        assert set(b)-set(chain[n])==set(pocket(N)[1:])|set(b[-2:])
        assert set(chain[n])-set(b)=={old}
    # Check every face of the first result as a candidate second move.
    second=Counter()
    for e in chain[1]:
        m=sum(x>=128 for x in (e[0],e[2]))
        candidate=insert(chain[1],e)
        v,h,l,p,c=analyse(candidate)
        assert (v,sum(h.values()),l,p,c)==(156,304,{4:156},0,0)
        assert set(remove(candidate,138))==set(chain[1])
        second[['exterior','seam','internal'][m],tuple(h.items())]+=1
    for k,v in sorted(second.items()):print("Second cut",k,v)
    for base in (138,128):
        b=remove(list(reversed(b)),base)
        assert set(b)==set(chain.pop(-2))
    print("Reverse both insertions, exact initial face table recovered.")
    # Both copies present as reference resources. Splice exchanges two B ends only.
    def pairs(edges):return {(a,r):(b,s) for a,r,b,s,t in edges}
    slots=pairs(flat()+pocket(128)+pocket(138))
    current=flat()
    for n in (128,138):
        old=current[0] if n==128 else current[-1]
        current=insert(current,old)
        a=old[:2]; c=(n,0)
        slots[a],slots[c]=slots[c],slots[a]
        assert slots==pairs(current+(pocket(138) if n==128 else []))
    print("Padded virtual port matchings verified after both right-mode exchanges.")

def signs():
    # Reduced seam Hilbert space. Left ends 0,1. Right ends 2,3.
    def signed(v):
        return tuple(sorted(v)),(-1 if v[0]>v[1] else 1)
    def wedge(r,s):
        return dict(signed((i,j)) for i in (0,r) for j in (1,s))
    before=wedge(2,3);after=wedge(3,2)
    def swap(d):
        o={}
        for pair,a in d.items():
            v,z=signed(tuple((0,1,3,2)[i] for i in pair))
            o[v]=a*z
        return o
    dot=lambda a,b: Q(sum(x*b.get(v,0) for v,x in a.items()),4)
    assert swap(before)==after and swap(after)==before
    assert dot(before,after)==0 and dot(swap(before),after)==1
    print("Bare and transported seam overlaps",dot(before,after),dot(swap(before),after))
    # Choice between flat and two pockets, after two adjacent two-state rotations.
    a,b=Q(4,5),Q(3,5)
    assert a*a+b*b==1
    print("Two substeps with example sine 3/5, probabilities",a*a,a*a*b*b,b**4)
    assert sum((a*a,a*a*b*b,b**4))==1

if __name__=='__main__':
    marking()
    geometry()
    signs()
