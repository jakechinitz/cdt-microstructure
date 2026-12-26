"""Independent finite-star and global dual-walk check. Standard library only."""
from collections import Counter,defaultdict,deque
from itertools import permutations,product,combinations
from pathlib import Path
import json
spheres=Path(__file__).resolve().parents[2]/'Free webs 2026-12-26'/'Four-link spheres'
def regular(n):
    # Vertex colour i is the sum of the four residues mod 4 (n=4).
    assert n==4
    for x in product(range(n),repeat=4):
        if sum(x)%4:continue
        for p in permutations(range(4)):
            y=list(x);cell=[tuple(y)]
            for j in p[:3]:
                y[j]=(y[j]+1)%n;cell.append(tuple(y))
            yield tuple(cell)
def audit(T):
    C=range(4);ident=tuple(C);F=defaultdict(list);E=defaultdict(list);V=defaultdict(list)
    assert len(set(T))==len(T)
    for i,t in enumerate(T):
        u=tuple(enumerate(t))
        for a in u:V[a].append(i)
        for ab in combinations(u,2):E[ab].append(i)
        for c in C:F[u[:c]+u[c+1:]].append((i,c))
    adj=defaultdict(list)
    for (a,c),(b,d) in F.values():
        assert c==d and a!=b
        adj[a].append((b,c));adj[b].append((a,c))
    def connected(rows,avoid):
        start=rows[0];seen={start};q=[start]
        for i in q:
            for j,c in adj[i]:
                if c not in avoid and j not in seen:seen.add(j);q.append(j)
        assert seen==set(rows)
    connected(list(range(len(T))),set())
    deg=Counter()
    for (a,b),rows in E.items():
        connected(rows,{a[0],b[0]})
        kind='opp' if b[0]-a[0]==2 else 'next'
        deg[kind,len(rows)]+=1
    stars=Counter()
    for (c,v),rows in V.items():
        connected(rows,{c})
        counts=[len({T[i][(c+j)%4] for i in rows}) for j in [1,2,3]]
        assert counts[0]==counts[2]==4
        assert len(rows)==2*sum(counts)-4 # spherical link, with connected circular edge links
        stars[len(rows)]+=1
    # Traverse the entire lifted dual graph, including noncontractible paths.
    start=(0,ident);q=deque([start]);seen={start}
    while q:
        i,p=q.popleft()
        for j,c in adj[i]:
            h=list(p);h[c-1],h[c]=h[c],h[c-1];x=(j,tuple(h))
            if x not in seen:seen.add(x);q.append(x)
    group=[p for i,p in seen if i==0]
    assert len(seen)==len(T)*len(group)
    assert all(sum(p[i]>p[j] for i,j in combinations(C,2))%2==0 for p in group)
    fixed=[k for k in C if all(p[k]==k for p in group)]
    return dict(vertices=len(V),tetrahedra=len(T),stars=dict(stars),
                degrees={f'{k}{s}':n for (k,s),n in sorted(deg.items())},
                full_group_order=len(group),invariant_steps=fixed,
                bad_edge_loops=sum(n for (k,s),n in deg.items() if s%(4 if k=='opp' else 6)))
if __name__=='__main__':
    out={'periodic':audit(list(regular(4)))}
    for f in sorted(spheres.glob('web_*.txt')):
        out[f.stem]=audit([tuple(map(int,l.split())) for l in f.read_text().splitlines() if l.strip()])
    print(json.dumps(out,indent=1))
