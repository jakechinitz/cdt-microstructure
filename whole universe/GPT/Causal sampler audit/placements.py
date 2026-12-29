import json,ast,collections,itertools
from directed_key import key,facets
s=json.load(open('directed.json'))
K=set(map(tuple,s[0]['simplices']))
A=set(map(tuple,s[0]['arrows']))
def unpack(lst):
    return {tuple(i for i in range(16) if m>>i&1) for m in lst if m}
out=[]
for line in open('sites.h'):
    if not line.startswith('{'):continue
    i,n,*ls=map(int,line.strip().strip(',{}').split(','))
    old=unpack(ls[:4]);new=unpack(ls[4:])
    assert old<=K and not (new&K)
    J=(K-old)|new
    child=s[i]
    e=child['sites'][sum(x['id']==i for x in out)]
    # For a move at a different placement, the three layer translations preserve arrows.
    for t in range(3):
        def translate(v):return (v+5*t)%15 if v!=15 else v
        def place(f):return tuple(sorted(map(translate,f)))
        if set(map(place,child['simplices']))==J:break
    else:raise AssertionError
    B={tuple(map(translate,f)) for f in child['arrows']}
    counts=collections.Counter(v for f in J for v in f)
    if n==2:
        # To recover the regular seed, the two vertices of degree 23 must lose 3 incidences each.
        edge=tuple(sorted(v for v,d in counts.items() if d==23))
        assert len(edge)==2 and set(facets(J,2)[edge])==new
        assert list(edge)==e
    else:
        assert [v for v,d in counts.items() if d==8]==[15]
        ends=set().union(*new)-{15}
        nonedges=set(itertools.combinations(sorted(ends),2))-set(facets(new,2))
        assert nonedges=={tuple(e)}
        assert len(A-B)==1 and len(B-A)==2
    out.append(dict(id=i,kind=child['kind'],edge=e,remove_simplices=sorted(old),add_simplices=sorted(new),remove_arrows=sorted(A-B),add_arrows=sorted(B-A)))
assert len(out)==51 and len({tuple(x['remove_simplices']) for x in out})==51
print('verified',len(out),'labelled placements and unique inverse sites')
with open('placements.json','x') as fp:json.dump(out,fp)
