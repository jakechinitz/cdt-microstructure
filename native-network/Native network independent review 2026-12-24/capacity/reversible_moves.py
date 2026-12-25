"""Fixed 138-cell motion. Geometry certificate, symmetry and unitarity tests.
References geometry.py and transition.py from the independent pocket audit.
"""
from slide_minimum import audit,example,meet,changed,G,describe,DS,analyse,summary,betti
from transition import compose,inv,rot
from collections import defaultdict,Counter
from itertools import combinations,product
import numpy as np
import networkx as nx

def arcs(w):
    t={}
    for e in w:
        a,r,b,s,_=e
        t[a,r]=(b,G(e))
        t[b,s]=(a,inv(G(e)))
    return t

def symmetries(w,other=None):
    # Propagate a full map from vertex 0 and an even tetrahedral frame.
    t=arcs(w)
    dst=t if other is None else arcs(other)
    for target in range(len(w)//2):
        for frame in rot:
            m={0:(target,frame)}
            stack=[0]
            ok=True
            while stack and ok:
                x=stack.pop()
                y,u=m[x]
                for r in range(4):
                    q,T=t[x,r]
                    z,T2=dst[y,u[r]]
                    new=z,compose(T2,compose(u,inv(T)))
                    if q not in m:
                        m[q]=new
                        stack.append(q)
                    elif m[q]!=new:
                        ok=False
                        break
            if ok:
                assert len({x for x,u in m.values()})==len(m)==len(w)//2
                yield m

def orbits(w,items):
    B={(a,r):k for k,(a,r,b,s,v) in enumerate(w)}
    B.update({(b,s):k for k,(a,r,b,s,v) in enumerate(w)})
    def image(m,e):
        a,r,b,s,v=e
        y,u=m[a]
        return B[y,u[r]]
    autos=list(symmetries(w))
    perms=[tuple(image(m,e) for e in w) for m in autos]
    assert all(len(set(p))==len(w) for p in perms)
    A={e[0] for e in w}
    side=[p for p,m in zip(perms,autos) if m[0][0] in A]
    print('automorphisms incl class exchange',len(perms),'preserving classes',len(side))
    which={(i,j):t for t,(i,j,_,h) in enumerate(items)}
    assert len(which)==len(items)
    unseen=set(which)
    while unseen:
        i,j=min(unseen)
        orb={tuple(sorted((p[i],p[j]))) for p in perms}
        assert orb<=unseen
        unseen-=orb
        print('orbit',meet(w,i,j),'size',len(orb),'representative',i,j)
        print('class-preserving suborbits',sorted({tuple(sorted(which[tuple(sorted((p[a],p[b])))] for p in side)) for a,b in orb}))
        yield {which[z] for z in orb}

def geometry(w,items):
    hosts=[]
    for t,item in enumerate(items):
        k,l,pair,h=item
        u=changed(w,item)
        A=meet(w,k,l)
        B=meet(u,k,l)
        assert A[2]==B[2]==1 and A[0]==A[1]+1 and B[0]==B[1]+1 and A[1]+B[1]==6
        assert all(a!=c and b!=d for (a,_,b,_,_),(c,_,d,_,_) in [(w[k],w[l])])
        assert len(set(w)-set(u))==len(set(u)-set(w))==2
        g=nx.Graph((a,b) for a,r,b,s,t in u)
        area=sum((a<128)!=(b<128) for a,b in g.edges())
        hosts.append((A[1],B[1],sum(h.values()),nx.edge_connectivity(g),area))
        u[k],u[l]=w[k],w[l]
        assert u==w
    print('old shared edges, new shared edges, loops, min bond cut, original patch cut',Counter(hosts))
    for family in [2,1]:
        item=next(z for z in items if meet(w,*z[:2])[1]==family)
        k,l,pair,h=item
        print('witness',list(map(describe,(w[k],w[l]))),'to',list(map(describe,pair)),h)
    return hosts

def unitary_overlap(w,items,types,orbs):
    # Two states at distance 4 can have a common output within two
    # replacements only by keeping exactly two entries from each. The
    # disjoint pairs exchange partner ports, forcing entire pairs.
    cnt=Counter()
    no=Counter()
    group={j:i for i,orbit in enumerate(orbs) for j in orbit}
    for (i,x),(j,y) in combinations(enumerate(items),2):
        if set(x[:2])&set(y[:2]):continue
        X=changed(w,x)
        Y=changed(w,y)
        assert len(set(X)-set(Y))==4
        both=changed(X,y)
        assert changed(Y,x)==both
        # Every partner port must be used once.
        indices=sorted(x[:2]+y[:2])
        common=[]
        for s in combinations(indices,2):
            out=list(Y)
            for k in s:out[k]=X[k]
            if len({(e[2],e[3]) for e in out})==len(w):common.append(out)
        assert len(common)==2 and w in common and both in common
        g=nx.Graph((a,b) for a,r,b,s,t in both)
        if any(g.degree(a)!=4 for a in g) or not nx.is_connected(g):kind='graph'
        else:
            from geometry import quotient
            v=quotient(both)[0]
            if any(len({v((a,p)) for p in range(10)})<10 for a in g):kind='pinch'
            else:
                nv,h,L,pf,pc=analyse(both)
                kind='link' if set(L)!={4} else 'possible'
                if types[i][0]==types[j][0]==2 and kind=='possible' and betti(both,2)!=3:kind='homology'
        a,b=sorted((types[i][0],types[j][0]))
        if kind!='possible':
            ij=tuple(sorted((group[i],group[j])))
            no[ij]+=1
            if group[i]==group[j]:print('blocked pair',i,j)
        if kind!='possible' and (a,b,kind) not in cnt:
            print('unique common output example',a,b,i,j,items[i][:2],items[j][:2],kind)
        cnt[a,b,kind]+=1
    print('two disjoint moves from the 138-site state',cnt)
    print('conflicts by symmetry orbit',no)
    assert no[1,1] and no[2,2]

def interference(w,items):
    # C3 orbit chosen in a fixed frame. All eight vertices and 12 edges.
    indices=(3,9,14)
    angle=.46
    for j in indices:
        a,b,pair,h=items[j]
        print('cube bit',j,list(map(describe,(w[a],w[b]))),'to',list(map(describe,pair)))
    assert len({k for j in indices for k in items[j][:2]})==6
    tabs=list(product((0,1),repeat=3))
    ops=np.zeros((3,8,8))
    perm=np.zeros((8,8))
    for col,x in enumerate(tabs):
        u=w
        for flag,j in zip(x,indices):
            if flag:u=changed(u,items[j])
        n,h,L,pf,pc=analyse(u)
        assert L=={4:n} and pf==pc==0 and sum(h.values())==280-4*sum(x)
        print('legal cube state',x,'points',n,'loops',h)
        perm[tabs.index(x[1:]+x[:1]),col]=1
        for i,j in enumerate(indices):
            assert meet(u,*items[j][:2])==((6,5,1) if x[i] else (2,1,1))
            y=list(x)
            y[i]^=1
            ops[i,tabs.index(tuple(y)),col]=(-1)**x[i-1]
    for a,b in combinations(ops,2):assert not np.any(a@b+b@a)
    raw=sum(ops)
    assert np.array_equal(raw,raw.T) and np.array_equal(raw@raw,3*np.eye(8))
    assert np.array_equal(perm@raw,raw@perm)
    K=raw/np.sqrt(3)
    V=lambda a:np.cos(a)*np.eye(8)-1j*np.sin(a)*K
    for a in [0,angle,np.pi/2]:
        U=V(a)
        assert np.linalg.norm(U.conj().T@U-np.eye(8))<1e-13
        assert np.linalg.norm(V(-a)@U-np.eye(8))<1e-13
    print('signed transitions at full mixing, column 000',np.round(abs(V(np.pi/2)[:,0])**2,6))
    # Compare signed and all-positive generators normalized equally.
    # Both evolve unitarily. Only the signed one is confined to one flip per tick.
    for op in [K,abs(K)]:
        d,v=np.linalg.eigh(op)
        U=(v*np.exp(-1j*angle*d))@v.T
        assert np.linalg.norm(U.conj().T@U-np.eye(8))<1e-13
        print('two-step entries',round((op@op)[3,0],10),'from 000 to 011 at t=.46',abs(U[3,0])**2)
    assert np.allclose(V(angle/2)@V(angle/2),V(angle))
    # Exact one-step protocol as a reduced three-shape example with arbitrary couplings.
    for a,b in [(1.,1.),(1.,2.)]:
        H=np.array([[0,a,b],[a,0.,0.],[b,0.,0.]])
        z,v=np.linalg.eigh(H)
        U=(v*np.exp(-1j*z*np.pi/(2*np.hypot(a,b))))@v.T
        assert np.allclose(U.conj().T@U,np.eye(3))
        print('three-shape readout at first maximum',a,b,np.round(abs(U[:,0])**2,6))

def cube(w,items,orbs):
    six=[items[j] for j in sorted(orbs[0])]
    assert len({i for x in six for i in x[:2]})==12
    n=Counter()
    from geometry import quotient
    states={}
    for bits in product((0,1),repeat=6):
        u=w
        for b,z in zip(bits,six):
            if b:u=changed(u,z)
        d=sum(bits)
        g=nx.Graph((a,b) for a,r,b,s,t in u)
        if any(g.degree(a)!=4 for a in g) or not nx.is_connected(g):
            print('excluded configuration',tuple(j for j,b in zip(sorted(orbs[0]),bits) if b),'connected',nx.is_connected(g),'minimum degree',min(dict(g.degree).values()))
            n[d,'graph']+=1
            continue
        v=quotient(u)[0]
        if any(len({v((a,p)) for p in range(10)})<10 for a in g):
            n[d,'pinch']+=1
            continue
        nv,h,L,pf,pc=analyse(u)
        if set(L)!={4}:n[d,'bad link']+=1;continue
        states[bits]=u
        if d==3 and betti(u,2)!=3:print('excluded configuration by Betti',tuple(j for j,b in zip(sorted(orbs[0]),bits) if b))
        n[d,sum(h.values()),betti(u,2),betti(u,3)]+=1
    print('combined changes',n,flush=True)
    m=Counter()
    for x,u in states.items():
        for i,z in enumerate(six):
            if x[i]:continue
            y=x[:i]+(1,)+x[i+1:]
            if y in states:
                m[meet(u,*z[:2]),meet(states[y],*z[:2])]+=1
    print('combined move neighborhoods',m)
    for js in [(0,1,2),(5,8,13)]:
        assert len({k for j in js for k in items[j][:2]})==6
        u=w
        for j in js:u=changed(u,items[j])
        g=nx.Graph((a,b) for a,r,b,s,t in u)
        sizes=sorted(map(len,nx.connected_components(g)))
        assert len(sizes)>1
        print('blocked triple',js,'component sizes',sizes)

def main():
    _,w,_,_=example()
    s=audit(w)
    print('start',analyse(w))
    summary(w,s)
    items=[z for z in s if sum(z[3].values())!=280]
    assert len(items)==18
    types=geometry(w,items)
    orbs=list(orbits(w,items))
    for x in s:
        if sum(x[3].values())==280: assert next(symmetries(w,changed(w,x)),None)
    first=[changed(w,items[min(orb)]) for orb in orbs]
    print('isomorphisms between last two output representatives',len(list(symmetries(first[1],first[2]))))
    unitary_overlap(w,items,types,orbs)
    cube(w,items,orbs)
    interference(w,items)

if __name__=='__main__':
    main()
