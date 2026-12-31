"""Two explicit closed triangulations with identical slice label sums.
Run after trace_check, from this directory. Generates no Monte Carlo samples.
"""
import itertools as it, json
from collections import Counter
from trace_check import faces, sphere, local

def build(tets, alternate, K=40):
    cells=set()
    assert K>=4 and K%2==0
    for t in range(K):
        for tet in tets:
            order=tet[::-1] if alternate and t%2 else tet
            for j in range(4):
                cell=tuple(sorted([(t,v) for v in order[:j+1]]+
                                  [((t+1)%K,v) for v in order[j:]]))
                assert len(set(cell))==5 and cell not in cells
                cells.add(cell)
    walls=Counter(f for simplex in cells for f in faces(simplex))
    assert set(walls.values())=={2}
    for t in range(K):
        assert {tuple(v for _,v in w) for w in walls if all(tt==t for tt,_ in w)}==set(tets)
    occ=Counter(it.chain.from_iterable(cells))
    kinds=Counter(tuple(sorted(Counter(t for t,v in c).values())) for c in cells)
    assert set(kinds)=={(1,4),(2,3)}
    hinges={tri for c in cells for tri in it.combinations(c,3)}
    spatial=sum(len(set(t for t,v in h))==1 for h in hinges)
    counts=[len(occ),kinds[1,4],kinds[2,3],spatial,len(hinges)-spatial]
    rows=[[occ[t,v] for v in range(8)] for t in range(K)]
    # Predicted 4D orders directly from ranks of spatial vertices.
    for t,row in enumerate(rows):
        check=[0]*8
        for tet in tets:
            for i,v in enumerate(tet):
                check[v]+=5 if not alternate else (8-2*i if t%2==0 else 2+2*i)
        assert row==check
    return dict(counts=counts,first_two_rows=rows[:2],peak=[max(row) for row in rows])

def verify():
    tets=sphere([(0,1,2,3),(0,1,2,5),(0,1,2,6)])
    a=build(tets,False)
    b=build(tets,True)
    assert a['counts']==b['counts'] and a['counts'][:3]==[320,1120,1120]
    assert a['peak']==[50]*40 and b['peak']==[80,44]*20
    q=local()['single_face_probs']
    return dict(fixed=a,alternating=b,subset_bound=4*sum(p*p for p in q))
if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
