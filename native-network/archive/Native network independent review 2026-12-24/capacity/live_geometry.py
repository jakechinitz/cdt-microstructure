"""Optional source audit. The dynamics has no table of final shapes."""
from history_orbits import *
from same_switch import adj,switched,webD,classify,meet,incidence
from resolution_seed import transport
from geometry import flat
from itertools import combinations
import json
def frames(D):
    seen={0:tuple(range(5))};q=[0]
    for a in q:
        for r in range(4):
            b,g=D[a,r];T=transport(r,g)
            h=tuple(seen[a][T.index(i)] for i in range(5))
            if b in seen:
                if seen[b]!=h:return None
            else:q.append(b);seen[b]=h
    return seen if 4*len(seen)==len(D) else None
def proposals(s):
    D=adj(s);lab=frames(D);assert lab
    pairs=defaultdict(list)
    for a,p in s:pairs[lab[a][4],lab[a][p]].append((a,p))
    n=len(s)//20
    assert len(pairs)==20 and all(len(l)==n for l in pairs.values())
    for role,ls in pairs.items():
        for (a,p),(b,q) in combinations(ls,2):
            match=[]
            for k in range(3):
                for l in range(3):
                    m=(a,p,b,q,k,l);Z=switched(s,m)
                    if all(tuple(lab[i][x] for x in range(5))==tuple(lab[v][x] for x in transport(r,g)) for i,r in [(a,p),(b,q)] for v,g in [Z[i,r]]):match.append((m,Z))
            assert len(match)==1
            m,Z=match[0]
            yield role,m,Z
def key(m):return frozenset((m[:2],m[2:4]))
def main():
    for fam in (L,M,B):
        assert all(frames(adj(s)) for s in fam.values())
        print('consistent current frames',len(fam))
    for w in (flat(2),flat(3),flat(4)):
        # geometry.flat uses the identity G map
        D={}
        for i,r,j,q,js in w:
            D[i,r]=(j,I);D[j,q]=(i,I)
        print('periodic flat',len(D)//4,'consistent',bool(frames(D)))
    allstat=Counter();cover=Counter()
    for c,s in M.items():
        prop=list(proposals(s))
        out={key(m):classify(webD(Z)) for role,m,Z in prop}
        actual={k for k,v in out.items() if v=='sphere'}
        known={key(m) for m,y in swaps[c]}
        assert known<=actual
        allstat.update(out.values())
        for m,y in swaps[c]:
            assert switched(s,m)==next(Z for role,p,Z in prop if key(p)==key(m))
        if c==en:
            assert actual==known
            label=frames(adj(s))
            cuts=[]
            for (a,p),(b,q) in combinations(s,2):
                links0=adj(s);seen={0};lst=[0]
                for x in lst:
                    for r in range(4):
                        y,g=links0[x,r]
                        if ((x,r) if x<10 else (y,g[r])) in [(a,p),(b,q)]:continue
                        if y not in seen:lst.append(y);seen.add(y)
                if len(seen)<20:cuts.append(((a,p),(b,q),seen))
            assert len(cuts)==1 and len(cuts[0][2])==10
            (a,p),other,side=cuts[0];seam=label[a][4],label[a][p]
            colors=list(seam)+sorted(set(range(5))-set(seam))
            def norm(x):return tuple(colors.index(t) for t in x)
            # Establish two sheets from the actual start, never from a destination list.
            for v in [side,set(range(20))-side]:
                assert len({(i//10,label[i][4]) for i in v})==10
            for role,m,Z in prop:
                for i,r in (m[:2],m[2:4]):
                    assert ((i in side)!=(adj(s)[i,r][0] in side))==(role==seam)
            stats={str(i)+str(j):out[key(m)] for role,m,Z in prop for i,j in [norm(role)]}
            print('initial cuts',len(cuts),'component sizes',len(side),20-len(side),'switch outcomes',stats)
            fn=Path('live_start.json')
            payload=json.dumps(dict(switches=stats,initial=[[a,p,b,*rot[g]] for (a,p),(b,g) in s.items()]),sort_keys=True)
            if fn.exists():assert fn.read_text()==payload
            else:fn.open('x').write(payload)
    print('all 19 current 20-cell inputs',allstat)
    for c,sw,add,back in getdata():
        s=B[c];prop={key(m):Z for role,m,Z in proposals(s)}
        for m,y,j in sw:
            cover[switched(s,m)==prop.get(key(m))]+=1
        for k,z in prop.items():
            if not any(key(m)==k for m,y,j in sw):cover[classify(webD(z))]+=1
    print('154 current 30-cell inputs, exact matches and extra outcomes',cover)
if __name__=='__main__':main()
