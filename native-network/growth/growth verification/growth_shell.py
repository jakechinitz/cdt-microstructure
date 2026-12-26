"""Deterministic Euclidean angle sum on a variable-resolution hyperfrustum.
Freudenthal end cubes, coned edge trapezoids, side 3-faces and body.
Coordinates normalized only for vertex identities. No growth law in this file."""
from itertools import permutations,combinations,product
import numpy as np
import math,csv
from collections import Counter,defaultdict
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
axes=range(3)
def simplices(m,n):
    # corners use time 0,1 followed by 3 comoving coordinates in [0,1]
    sides=defaultdict(list)
    body=(F(1,2),)+(F(1,2),)*3
    for t,k in enumerate((m,n)):
        for origin in product(range(k),repeat=3):
            for perm in permutations(axes):
                u=list(origin)
                def v():return (F(t),)+tuple(F(i,k) for i in u)
                tet=[v()]
                for i in perm:
                    u[i]+=1;tet.append(v())
                yield [body]+tet
                for f in combinations(tet,3):
                    for i in axes:
                        x=f[0][i+1]
                        if x in (0,1) and all(p[i+1]==x for p in f):
                            sides[i,x].append(list(f))
    for i,j in combinations(axes,2):
        for x,y in product(range(2),repeat=2):
            def v(t,u):
                a=[u]*3;a[i]=x;a[j]=y
                return (t,)+tuple(a)
            mid=v(F(1,2),F(1,2))
            for t,k in enumerate((m,n)):
                for l in range(k):
                    tri=[mid,v(t,F(l,k)),v(t,F(l+1,k))]
                    for key in ((i,x),(j,y)):sides[key].append(tri)
            for z in (0,1):
                for key in ((i,x),(j,y)):sides[key].append([mid,v(0,z),v(1,z)])
    for (i,x),triangles in sides.items():
        c=[F(1,2)]*4;c[i+1]=x
        for f in triangles:yield [body,tuple(c)]+f
def features(points):
    return [(i,a) for i,a in enumerate(points[0]) if a in (0,1) and all(p[i]==a for p in points)]
def topology(m,n):
    sets=list(simplices(m,n))
    ids={v:i for i,v in enumerate(sorted({p for s in sets for p in s}))}
    X=np.array(list(ids),float)
    S=np.array([[ids[v] for v in s] for s in sets])
    faces=Counter(tuple(sorted(f)) for s in S for f in combinations(s,4))
    boundary=Counter()
    for f,count in faces.items():
        tag=features(X[list(f)])
        assert count==(1 if tag else 2)
        if tag: boundary[tag[0]]+=1
    assert boundary[0,0]==6*m**3 and boundary[0,1]==6*n**3
    for i in axes:
        def edge(x):
            return {tuple(sorted(tuple(np.delete(X[j],i+1)) for j in f)) for f,c in faces.items()
                    if c==1 and features(X[list(f)])==[(i+1,x)]}
        assert edge(0)==edge(1)
    return X,S
def graph(k):
    # Torus of even width in small cubes, at least four. Face keys preserve wraparound.
    assert k>=4 and k%2==0
    adj=defaultdict(list)
    for o in product(range(k),repeat=3):
        for p in permutations(axes):
            y=list(o);v=[o]
            parity=sum(p[i]>p[j] for i,j in combinations(axes,2))
            for i in p:
                y[i]=(y[i]+1)%k;v.append(tuple(y))
            for f in combinations(v,3):adj[tuple(sorted(f))].append((o,p,(sum(o)+parity)%2))
    edges=defaultdict(set)
    for pair in adj.values():
        a,b=pair
        assert a[2]!=b[2]
        edges[a].add(b);edges[b].add(a)
    assert len(edges)==6*k**3 and all(len(v)==4 for v in edges.values())
    start=next(iter(edges));todo=[start];seen={start}
    while todo:
        for v in edges[todo.pop()]:
            if v not in seen:seen.add(v);todo.append(v)
    assert len(seen)==len(edges)
    print('dual grid',k,len(edges),'tetrahedra',len(adj),'relationships')
def formula(a,b,T):
    s=(b-a)/(2*T)
    return 6*(b*b-a*a)*math.atan(s)-6*T*(a+b)*math.sqrt(1+2*s*s)*math.asin(s*s/(1+s*s))
def evaluate(m,n,a,b,T):
    X,S=topology(m,n)
    Y=X.copy()
    Y[:,1:]=(Y[:,1:]-.5)*(a+(b-a)*Y[:,:1]);Y[:,0]*=T
    L=Y[S[:,1:]]-Y[S[:,:1]]
    V=np.abs(np.linalg.det(L))/24
    assert np.min(V)>1e-12
    assert abs(sum(V)-T*(a+b)*(a*a+b*b)/4)<1e-9
    N=np.vstack((-np.ones(4),np.eye(4)))
    W=N@np.linalg.inv(L@L.transpose(0,2,1))@N.T
    rings=defaultdict(list)
    for i,j in combinations(range(5),2):
        f=[k for k in range(5) if k not in (i,j)]
        th=np.arccos(-W[:,i,j]/np.sqrt(W[:,i,i]*W[:,j,j]))
        for vertices,angle in zip(S[:,f],th):rings[tuple(sorted(vertices))].append(angle)
    log=[];pack=[];null=[];counts=Counter()
    for f,angles in rings.items():
        tag=features(X[list(f)])
        if len(tag)<2:
            null.append(abs(sum(angles)-(math.pi if tag else 2*math.pi)))
            continue
        assert len(tag)==2
        hor=tag[0][0]==0
        mult=2 if hor else 4
        e=Y[list(f)[1:]]-Y[f[0]]
        area=math.sqrt(np.linalg.det(e@e.T))/2
        d=(math.pi if hor else 2*math.pi)-mult*math.fsum(angles)
        counts['end' if hor else 'side']+=1
        log.append(area*d/mult)
        # open end packet evaluated on a boundary with pi normalization.
        c=math.log(2)/(2*math.pi)
        row=[]
        for M in (1000,100000):
            lo=2*math.floor(M*area/2)
            assert lo>0
            p=(M*area-lo)/2
            row.append((lo*d+math.log1p(p*math.expm1(2*c*d))/c)/M/mult)
        pack.append(row)
    exact=formula(a,b,T)
    assert max(null)<2e-10 and abs(sum(log)-exact)<2e-10
    return [m,n,a,b,T,len(X),len(S),len(rings),max(null),sum(V),sum(log),exact,*np.sum(pack,axis=0)]
def main():
    for k in (4,6,8):graph(k)
    rows=[]
    for vals in [(1,1,2,2,2),(2,3,2,2,2),(2,2,2,3,2),(2,3,2,3,2),(3,2,3,2,2),(3,4,3,4,3),(4,4,3,4,3)]:
        out=evaluate(*vals);rows.append(out)
        print(*[round(float(t),11) for t in out])
    assert abs(rows[3][10]-rows[4][10])<1e-10
    with open(here/'growth_shell.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m n a b T vertices simplices triangles max_flat_deficit V4 angular direct_formula packet1000 packet100000'.split());w.writerows(rows)
if __name__=='__main__':main()
