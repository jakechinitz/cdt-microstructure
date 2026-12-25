"""Two ways to group the same graph reset. Deterministic, no simulation."""
from collections import Counter,defaultdict
from pathlib import Path
from math import log,log2,pi,sqrt,comb,prod
from itertools import product
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'pocket'))
from transition import flat,insert
from shared import p,P
assert __debug__

def color(bonds):
    A={a for a,r,b,s,g in bonds}
    B={b for a,r,b,s,g in bonds}
    E={(a,b) for a,r,b,s,g in bonds}
    assert len(E)==len(bonds)==4*len(A)==4*len(B) and not A&B
    colors={}
    for k in range(4):
        neighbors=defaultdict(list)
        for a,b in sorted(E): neighbors[a].append(b)
        match={}
        def augment(a,seen):
            for b in neighbors[a]:
                if b in seen:continue
                seen.add(b)
                if b not in match or augment(match[b],seen):
                    match[b]=a
                    return True
            return False
        for a in sorted(A):assert augment(a,set())
        assert set(match)==B and set(match.values())==A
        for b,a in match.items():
            E.remove((a,b))
            colors[a,b]=k
    assert not E
    return A,B,colors

def schedules(bonds):
    A,B,f=color(bonds);n=len(A)+len(B)
    groups=[defaultdict(list),defaultdict(list)]
    for (a,b),k in f.items():
        groups[0][a].append(('bond',a,b))
        if k==0:groups[0][a].extend([('res',a),('res',b)])
        groups[1][a if k<2 else b].append(('bond',a,b))
    for x in A|B:groups[1][x].append(('res',x))
    ref=sorted([('res',x) for x in A|B]+[('bond',a,b) for a,b in f])
    counts=[]
    for size,G in zip((4,2),groups):
        assert sorted(r for block in G.values() for r in block)==ref
        assert all(len(block)==size+size//2 for block in G.values())
        assert all(owner in r[1:] for owner,block in G.items() for r in block if r[0]=='bond')
        assert all(sum(r[0]=='bond' for r in block)==size for block in G.values())
        assert prod(4**size*105**(size//2) for k in G)==1680**n
        assert prod(105**(size//2) for k in G)==105**n
        counts.append((len(G),len(G)*comb(size,2)))
    assert counts==[(n//2,3*n),(n,n)]
    return n,counts

def matching_control():
    # Shared classical ensemble: choose a common four-set and random bijection to
    # four edge colors. This checks local marginals; it is not the Q.11 state.
    from itertools import permutations
    for s in P:
        assert abs(sum(P[s]/24 for z in permutations(s))-P[s])<1e-14
    single_ok=1-sum(24*p[i]*p[j]*p[k]*p[l] for i,j,k,l in P)
    print("independent A record test: probability one B has a collision",single_ok)
    # Disjoint B stars give independent tests.
    for L in (4,6,8):
        stars=defaultdict(set)
        for a,r,b,s,t in flat(L):stars[b].add(a)
        used=set();chosen=[]
        for b,star in sorted(stars.items()):
            if not used&star:
                used.update(star);chosen.append(b)
        assert len(used)==4*len(chosen)
        print("L, disjoint B stars, upper bound on all B injective",L,len(chosen),(1-single_ok)**len(chosen))

def price():
    m=2.3219;dm=.0009
    v=pi*m**4/24
    for f in [.5,1]:
        a=(6*sqrt(2)*f*v)**(1/3)
        area=sqrt(3)*a*a/4
        ratio=area/(4*log(2))
        assert abs(ratio-.10551926870131369*(2*f)**(2/3)*m**(8/3))<1e-12
        print("events/site, a/L*, area/L*^2, G0/G*, fit-only error, a^2/G0",f,a,area,ratio,ratio*8*dm/(3*m),a*a/ratio)
        if f==.5:
            print("event fraction implied IF bare equality is imposed",f*ratio**(-1.5))
    print("bits/site owner, owner plus other orientations, loose shared+orientation, residual rank, residual entropy, local register",
          .5*log2(1680),.5*log2(1680)+.5,log2(98),log2(105),-sum(z*log2(z/3) for z in P.values()),log2(1680))
    for n in (10,128,138,148):
        print("N, excess log2 rank over loose, over injective owner+all orientations",n,n*log2(105/98),n*(log2(105)-.5*log2(3360)))
    # Counterexample to exact renewal by exchanging two live registers.
    s=np.array([[1.,0.],[0.,0.]]);vac=np.diag([.61,.39])
    swap=np.eye(4)[[0,2,1,3]]
    x=swap@np.kron(s,vac)@swap.T
    assert np.allclose(x,np.kron(vac,s)) and not np.allclose(x,np.kron(vac,vac))

def tensor_check():
    # Small tensor witness. Two adjacent complete bond factors and two residuals.
    # Check equality on every matrix unit, including off-diagonal inputs, after reordering.
    # Replacing each active factor moves its whole old state to the old register.
    omega=np.array([0.,1.,1.,0.])/sqrt(2)
    pure=np.outer(omega,omega)
    sigma=np.diag([.6,.4])
    full=np.kron(np.kron(pure,pure),np.kron(sigma,sigma))
    grouped=np.kron(np.kron(pure,sigma),np.kron(pure,sigma))
    reordered=grouped.reshape(4,2,4,2,4,2,4,2).transpose(0,2,1,3,4,6,5,7).reshape(64,64)
    assert np.allclose(full,reordered)
    assert np.linalg.matrix_rank(full)==4
    # Isometric output for one old basis index j is |fresh,purifier> times |j>.
    v=np.kron(omega,np.diag(np.sqrt(np.diag(sigma))).reshape(-1))
    w=np.kron(v,v).reshape(4,2,2,4,2,2).transpose(0,3,1,4,2,5).reshape(64,4)
    w2=np.kron(np.kron(omega,omega),np.diag(np.sqrt(np.diag(np.kron(sigma,sigma)))).reshape(-1)).reshape(64,4)
    assert np.allclose(w,w2)
    U=np.kron(np.eye(64),w.reshape(-1,1))
    assert np.allclose(U.T@U,np.eye(64))
    assert np.allclose(w@w.T,full)
    print("small tensor test: prepared pure vector discrepancy",np.max(abs(w-w2)),"Gram error",np.max(abs(U.T@U-np.eye(64))))

if __name__=="__main__":
    web=flat()
    print("N, (groups, co-renewed adjacent edge pairs) per schedule")
    for i in range(3):
        print(schedules(web))
        if i==0:web=insert(web,web[0])
        elif i==1:
            for e in web:assert schedules(insert(web,e))[0]==148
            print("all",len(web),"second locations checked")
            web=insert(web,web[-1])
    matching_control()
    price()
    tensor_check()
