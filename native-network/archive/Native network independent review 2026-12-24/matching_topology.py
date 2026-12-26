"""Topology diagnostics for static perturbations of the 128 cage diamond. No MC."""
from cage_check import flat_raw,links,rot,inv,maps,Join,moves,tri,unpack,ports
from growth import advance,share
from collections import Counter
from itertools import product
def rank2(columns):
    basis={}
    for x in columns:
        while x:
            i=x.bit_length()
            if i not in basis:
                basis[i]=x;break
            x^=basis[i]
    return len(basis)
def primal(raw,V,E):
    # Segment classes and boundary of each hexagon, once on the A side.
    ee=Join(128*12);vv=Join(128*10)
    for ix,val in enumerate(raw):
        a,r=divmod(ix,4);b,g=divmod(val,12);b+=64
        vs,es=maps[r,g]
        for x,y in es:ee.glue(12*a+x,12*b+y)
        for x,y in vs:vv.glue(10*a+x,10*b+y)
    ids={ee.find(i) for i in range(128*12)}
    assert len(ids)==E
    from cage_check import edges,m
    boundary={}
    for a in range(128):
        for k,(r,i,j) in enumerate(edges):
            e=ee.find(12*a+k)
            x=(1<<vv.find(a*10+j))^(1<<vv.find(a*10+m(r,i)))
            assert boundary.setdefault(e,x)==x
    assert rank2(boundary.values())==V-1
    faces=[]
    for a in range(64):
        for r in ports:
            z=w=0
            for k,_ in maps[r,0][1]:
                e=ee.find(12*a+k)
                z^=1<<e;w^=boundary[e]
            assert w==0
            faces.append(z)
    return E-(V-1)-rank2(faces)
def dual(raw,E):
    # Independent calculation on the adjacency graph with a disc on every circuit.
    adj,codes=unpack(raw);nxt=[];cross=[]
    for k in range(128):
        for h,(i,j,l) in enumerate(tri):
            r=6-i-j-l;b=adj[k][r];g=codes[k][r]
            nxt.append(24*b+advance[g][h])
            cross.append(4*k+r if k<64 else 4*b+rot[g][r])
    boundary=[(1<<(i//4))^(1<<(64+v//12)) for i,v in enumerate(raw)]
    assert rank2(boundary)==127
    seen=set();circuits=[]
    for x in range(len(nxt)):
        if x in seen:continue
        y=x;z=w=0
        while y not in seen:
            seen.add(y);z^=1<<cross[y];w^=boundary[cross[y]];y=nxt[y]
        assert x==y and w==0
        circuits.append(z)
    assert len(circuits)==2*E
    return 256-127-rank2(circuits)
def assess(raw):
    V,E,X,bad,L=links(raw)
    if bad:return 'link failure'
    b=primal(raw,V,E)
    assert dual(raw,E)==b
    return 'links pass b1='+str(b)
def triples(f):
    # Three A sites sharing B0 on ports 0,1,2. Each selects one other edge.
    A=[f[i::4].index(0) for i in range(3)]
    for p in product(*[[j for j in ports if j!=i] for i in range(3)]):
        for direction in (1,-1):
            to=[(i+direction)%3 for i in range(3)]
            allowed=[[h for h,G in enumerate(rot) if G[p[i]]==p[to[i]]] for i in range(3)]
            for h in product(*allowed):
                v=f.copy()
                for i,j in enumerate(to):v[4*A[i]+p[i]]=f[4*A[j]+p[j]]+h[i]
                yield v
if __name__=='__main__':
    f=flat_raw()
    print('flat',assess(f))
    first=Counter((k,assess(v)) for k,v in moves(f))
    print('single proposals',first,flush=True)
    hist=Counter()
    for h in product(*[[i for i,g in enumerate(rot) if g[p]==p] for p in ports]):
        v=[a+h[j%4] for j,a in enumerate(f)]
        V,E,X,bad,L=links(v)
        hist[sum(share(*unpack(v),2*E))/128,bool(bad)]+=1
    print('uniform by port, (six share, link failure)',hist,flush=True)
    tr=Counter(assess(v) for v in triples(f))
    assert sum(tr.values())==1458
    print('3-way local changes, independent frames',tr)
