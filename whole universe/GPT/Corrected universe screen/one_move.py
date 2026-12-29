"""Necessary graph conditions to change odd girth, independent of acceptance weights."""
from winding import *
from verify import facets
from collections import defaultdict
def edge(i,j):return (i,j) if i<j else (j,i)
def scan(path):
    K,T,L,B=lengths(path,True)
    V=sorted(set().union(*K));idx=dict(zip(V,range(len(V))));n=len(V)
    def bit(i,j):return B.get(edge(i,j),0)
    adj=defaultdict(set)
    row=[];col=[]
    for (x,y) in L:
        adj[x].add(y);adj[y].add(x)
        for h in (0,1):
            row.append(idx[x]+h*n);col.append(idx[y]+(h^bit(x,y))*n)
    G=csr_matrix((np.ones(len(row)),(row,col)),shape=(n*2,n*2))
    # Distances from every base vertex in the double cover.
    D,P=shortest_path(G,directed=False,unweighted=True,method='D',indices=np.arange(n),return_predecessors=True)
    circ=np.diag(D[:,n:]);g=int(circ.min());a=int(circ.argmin());p=n+a;loop=set()
    while p!=a:loop.add(p%n);p=P[a,p]
    assert len(loop)==g
    # Does deletion of a single vertex kill all shortest loops? Test one loop's vertices.
    core=[]
    for v in loop:
        ids=np.delete(np.arange(n),v);allids=np.r_[ids,ids+n]
        H=G[allids][:,allids]
        src=[i for i,m in enumerate(ids) if circ[m]==g]
        if src and np.any(shortest_path(H,directed=False,unweighted=True,method='D',indices=src)[np.arange(len(src)),np.array(src)+n-1]==g):continue
        core.append(V[v])
    def can(x,y,m):
        return D[idx[x],idx[y]+n*(1^bit(x,m)^bit(y,m))]==g-2
    cand=[]
    if g>3:
        for w,s in facets(K,4).items():
            x,y=sorted(set().union(*s)-set(w))
            if y not in adj[x] and can(x,y,w[0]):
                cand.append((x,y,w))
    inv=[]
    for (m,),star in facets(K,1).items():
        if g==3 or len(star)>80 or len(star)%2:continue
        # A removable edge midpoint has precisely one endpoint per simplex.
        for x,y in combinations(sorted(adj[m]),2):
            if y not in adj[x] and can(x,y,m) and all((x in s)^(y in s) for s in star):
                inv.append((x,y,m))
    return dict(file=path.name,length=g,on_min=int((circ==g).sum()),vertices=n,core=len(core),possible24=len(cand),possible_unsplit=len(inv)),(core,cand,inv)
if __name__=='__main__':
    import json
    files=sorted(Path().glob('n*.txt'))+sorted(p for p in Path().glob('match*.txt') if 'start' not in p.name)
    with open('one_move.csv','x',newline='') as out,open('candidates.jsonl','x') as det:
        for i,p in enumerate(files):
            z,extra=scan(p)
            if not i:w=csv.DictWriter(out,fieldnames=z);w.writeheader()
            w.writerow(z);out.flush();print(json.dumps([p.name,extra]),file=det,flush=True)
            if any(map(len,extra)):print(z,flush=True)
