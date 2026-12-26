"""Measure recorded networks after the simulation. All origins, all slices, no random sampling."""
import json, math, csv, itertools, sys, re
from pathlib import Path
from collections import deque,Counter
from statistics import mean
from six_loop_check import graph,volumes
from pilot import trace,out
tri=list(itertools.permutations(range(4),3))
rot=[p for p in itertools.permutations(range(4)) if sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2==0]
inv=[tuple(p.index(j) for j in range(4)) for p in rot]
advance=[[tri.index((g[6-a-b-c],g[a],g[c])) for a,b,c in tri] for g in rot]
def unpack(raw):
    n=len(raw)//4
    adj=[[None]*4 for _ in range(2*n)]
    code=[[None]*4 for _ in range(2*n)]
    for i,v in enumerate(raw):
        a,p=divmod(i,4)
        b,g=divmod(v,12)
        b+=n
        q=rot[g][p]
        assert adj[b][q] is None
        adj[a][p],adj[b][q]=b,a
        code[a][p],code[b][q]=g,rot.index(inv[g])
    assert all(None not in r and len(set(r))==4 for r in adj)
    return adj,code
def share(adj,code,expected):
    nxt=[]
    for i,row in enumerate(adj):
        for j,(a,b,c) in enumerate(tri):
            p=6-a-b-c
            nxt.append(24*row[p]+advance[code[i][p]][j])
    used=bytearray(len(nxt));cycles=0;counts=[0]*len(adj)
    for j in range(len(nxt)):
        if used[j]:continue
        k=j;cells=[]
        while not used[k]:
            cells.append(k//24)
            used[k]=1;k=nxt[k]
        assert k==j
        cycles+=1
        if len(cells)==6:
            for i in cells:counts[i]+=1
    assert cycles==expected
    return [c/24 for c in counts]
def spatial(adj,ref):
    N=len(adj)
    sizes=[];halves=[];hist=[0]*N;worst=0;err=0
    for i in range(N):
        d=[-1]*N;d[i]=0;q=[i];counts=[0]*N
        for j in q:
            counts[d[j]]+=1
            for v in adj[j]:
                if d[v]==-1:d[v]=d[j]+1;q.append(v)
        sizes.append(len(q));worst=max(worst,d[q[-1]])
        if 2*len(q)>=N:halves.append(d[q[(N-1)//2]])
        c=0
        for r,u in enumerate(counts):
            c+=u;hist[r]+=c
            if 0<r<len(ref):err+=abs(c-ref[r])
    curve=[v/N for v in hist[:max(worst+1,len(ref))]]
    return dict(mean_cells=curve,diameter=worst if min(sizes)==N else None,
        components=int(round(sum(1/c for c in sizes))),reachable_fraction=sum(sizes)/N**2,
        half_radius=mean(halves) if len(halves)==N else None,
        origin_error=err/(N*N*(len(ref)-1)),mean_error=sum(abs(curve[r]-ref[r]) for r in range(1,len(ref)))/(N*(len(ref)-1)))
def references():
    for L in (4,8):
        g=graph(L,False);ref=volumes(g)
        for tube in (False,True):
            G=graph(L,tube);n=L**3
            raw=[12*(b-n) for a in G[:n] for b in a]
            a,c=unpack(raw)
            assert a==G and min(share(a,c,8*n))==1
            d=spatial(a,ref)
            assert d['mean_cells']==volumes(a)
            assert (d['origin_error']>0)==tube
            print(L,'tube' if tube else 'diamond',d['diameter'],d['mean_cells'][5],d['origin_error'],flush=True)
def analyse(f):
    log=[line for line in f.with_suffix('.txt').read_text().splitlines() if 'six-loop share' in line]
    frames=trace(f)
    assert len(log)==len(frames)==9
    detailed=[];rows=[]
    for line,m in zip(log,frames):
        L=m['L'];n=L**3;ref=volumes(graph(L,False));layer=L**2;cut=(L//2)*layer
        per=[]
        for t,raw in enumerate(m['ports']):
            adj,c=unpack(raw)
            v=share(adj,c,m['cycles'][t])
            per.append(dict(t=t,six=mean(v),six_prep_A=mean(v[:cut]),six_other_A=mean(v[cut:n]),
                six_B=mean(v[n:]),layers_A=[mean(v[i:i+layer]) for i in range(0,n,layer)],**spatial(adj,ref)))
        row={'sweep':m['w']}
        for k in ('six','six_prep_A','six_other_A','six_B','origin_error','mean_error','components','reachable_fraction','half_radius','diameter'):
            row[k]=mean(o[k] for o in per) if all(o[k]!=None for o in per) else None
        for r in (2,3,4,5,8):row['ball'+str(r)]=mean(o['mean_cells'][r] for o in per)
        assert abs(row['six']-float(line.split('six-loop share ')[1].split()[0]))<.000501
        assert abs(row['six']-row['six_B'])<1.e-10
        detailed.append(dict(summary=row,slices=per));rows.append(row)
    with f.with_suffix('.growth.json').open('x') as target:json.dump(detailed,target)
    with f.with_suffix('.csv').open('x',newline='') as target:
        w=csv.DictWriter(target,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print(f.stem,*(round(rows[-1][k],4) if rows[-1][k]!=None else None for k in ('six','six_prep_A','six_other_A','ball5','half_radius','origin_error','components')),flush=True)
if __name__=='__main__':
    if sys.argv[1:]==['check']:references()
    else:
        for f in sorted(out.glob('seed*.jsonl')):
            if f.with_suffix('.txt').exists() and not f.with_suffix('.growth.json').exists():analyse(f)
