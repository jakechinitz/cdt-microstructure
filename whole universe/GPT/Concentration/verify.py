"""Standalone integer checks of every positive arc certificate. Standard library only."""
from collections import defaultdict,Counter
from pathlib import Path
from itertools import combinations
import sys,csv
sys.path.insert(0,'../Local mixing')
from verify_clocks import adj
def check(mode,stem,cuts):
    path=Path(stem) if mode=='turn' else Path('../Local mixing')/stem
    r=[list(map(int,row.split())) for row in path.with_suffix('.txt').read_text().splitlines()]
    w=[[0]+list(map(int,row.split())) for row in path.with_suffix('.wind').read_text().splitlines()]
    assert len(w)==len(r)
    den,*phi=map(int,Path(f'{mode}_{stem}_arc.clk').read_text().split())
    vertices=sorted(set(v for p in r for v in p[:5]))
    assert len(phi)==len(vertices) and den>0
    u=dict(zip(vertices,phi));times=[];d={};info={}
    for p,z in zip(r,w):
        t=[u[x]+a*den for x,a in zip(p,z)]
        g=[s-t[0] for s in t[1:]];J=adj(tuple(p[5:]))
        assert sum(g[i]*g[j]*J[i][j] for i in range(4) for j in range(4))>0
        assert any(p[5:])
        for (i,j),a in zip(combinations(range(5),2),p[5:]):
            x,y=p[i],p[j];delta=t[j]-t[i]
            assert not a or delta*a>0
            assert info.setdefault((x,y),(a,delta))==(a,delta)
            assert info.setdefault((y,x),(-a,-delta))==(-a,-delta)
        times.append(t)
    phases=set()
    for F in cuts:
        h=u[F[0]]%den
        assert len(F)==len(set(F))==5 and h not in phases and all(u[x]%den==h for x in F)
        assert all(info[x,y]==(0,0) for x,y in combinations(F,2))
        phases.add(h);walls=Counter()
        for p,t in zip(r,times):
            lo=min(t);hi=max(t)
            first=-((h-lo)//den);last=(hi-h)//den
            for turn in range(first,last+1):
                val=h+den*turn
                assert val==lo or val==hi
                face=tuple(sorted(x for x,y in zip(p,t) if y==val))
                assert set(face)<=set(F)
                if len(face)==4:walls[face]+=1
        assert walls==Counter({w:2 for w in combinations(sorted(F),4)})
    return len(phases)
if __name__=='__main__':
    packs=defaultdict(list);results=defaultdict(Counter)
    for row in csv.DictReader(open('cuts_exact.csv')):
        packs[row['mode'],row['stem']].append(tuple(map(int,row['vertices'].split())))
    for row in csv.DictReader(open('arcs.csv')):
        mode=row['mode'];s=row['stem'];n=int(row['simultaneous'])
        results[mode][n]+=1
        if n:assert check(mode,s,[packs[mode,s][int(i)] for i in row['indices'].split()])==n
    print(results)
