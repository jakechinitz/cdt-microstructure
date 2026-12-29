"""Secondary diagnostic. Shortest cycle with odd winding around the S1.
No inherited time slicing or original vertex identities required."""
from verify import read
import numpy as np,sys,csv
from pathlib import Path
from itertools import combinations
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
def lengths(path,details=False):
    K,T,L=read(path,True)
    # Over F2 gauge all tree edges to zero, then solve the triangle cocycle constraints.
    vs=sorted(set().union(*K));id_={v:i for i,v in enumerate(vs)}
    n=len(vs);tree=set();adj={v:set() for v in vs}
    for i,j in L:adj[i].add(j);adj[j].add(i)
    q=[max(vs,key=lambda v:len(adj[v]))];seen=set(q)
    for v in q:
        for u in sorted(adj[v]-seen):
            tree.add(tuple(sorted((v,u))));q.append(u);seen.add(u)
    assert len(tree)==n-1
    bits={e:1<<i for i,e in enumerate(sorted(L.keys()-tree))}
    tri={f for s in K for f in combinations(s,3)}
    piv={}
    for i,j,k in sorted(tri):
        r=bits.get((i,j),0)^bits.get((j,k),0)^bits.get((i,k),0)
        while r:
            h=r.bit_length()-1
            if h not in piv:piv[h]=r;break
            r^=piv[h]
    free=set(range(len(bits)))-piv.keys()
    assert len(free)==1
    vec=1<<free.pop()
    for i in sorted(piv):
        if (vec&piv[i]).bit_count()%2:vec|=1<<i
    assert all((vec&v).bit_count()%2==0 for v in piv.values())
    if details:return K,T,L,{e:int(bool(vec&b)) for e,b in bits.items()}
    # A shortest odd cycle crosses a cut edge. Start only at heads of those edges.
    def dist(directed):
        row=[];col=[];heads=set()
        for (i,j),l in L.items():
            if directed and not l:continue
            a,b=id_[i],id_[j];odd=bool(vec&bits.get((i,j),0))
            if directed and l==-1:a,b=b,a
            if odd:heads.add(b)
            for lift in (0,1):
                row.append(a+lift*n);col.append(b+(lift^odd)*n)
        if not heads:return None
        g=csr_matrix((np.ones(len(row)),(row,col)),shape=(2*n,2*n))
        r=np.array(sorted(heads))
        D=shortest_path(g,directed=directed,unweighted=True,method='D',indices=r)
        d=D[np.arange(len(r)),r+n].min()
        return int(d) if np.isfinite(d) else None
    return dict(file=path.name,edges=len(L),timelike=len(T),shortest=dist(False),timelike_loop=dist(True))
if __name__=='__main__':
    b=int(sys.argv[1])
    with open(f'winding_b{b}.csv','x',newline='') as out:
        for i,path in enumerate(sorted(Path().glob(f'n*_b{b}*.txt'))):
            r=lengths(path)
            if not i:
                w=csv.DictWriter(out,fieldnames=r);w.writeheader()
            w.writerow(r);out.flush()
