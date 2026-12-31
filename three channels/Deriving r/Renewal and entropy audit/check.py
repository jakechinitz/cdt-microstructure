"""Deterministic audit. No simulator. Default reads the four archived profile files."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import acos, pi, exp, log, sqrt, fsum
from pathlib import Path
import json, sys

def faces(T, n):
    return (frozenset(f) for f in combinations(sorted(T), n))

def mixed(T):
    return len({x[0] for x in T}) == 2

def slab():
    signs=list(product((0,1),repeat=4))
    def tet(z,k):
        return frozenset((int(i>=k),i,b) for i,b in enumerate(z))
    S={tet(z,k)|tet(z,k+1) for z in signs for k in range(4)}
    assert len(S)==64
    walls=Counter(w for s in S for w in faces(s,4))
    bd={tet(z,k) for k in (0,4) for z in signs}
    assert {w for w,n in walls.items() if n==1}==bd and max(walls.values())==2
    triangles=defaultdict(list)
    for s in S:
        for h in faces(s,3):
            if mixed(h): triangles[h].append(s-h)
    hist=Counter()
    err=0.
    b=log(2)/(2*pi)
    for h,l in triangles.items():
        G=defaultdict(set)
        for u,v in l: G[u].add(v); G[v].add(u)
        assert all(len(n)==2 for n in G.values()) and len(G)==len(l)
        reached=set()
        todo=[next(iter(G))]
        while todo:
            x=todo.pop()
            if x not in reached:
                reached.add(x)
                todo.extend(G[x]-reached)
        assert reached==set(G)
        hist[len(l)]+=1
        angle=len(l)*acos(1/4)
        err=max(err,abs(2*exp(-b*angle)-exp(b*(2*pi-angle))))
    assert err<1e-13
    cuts=[]
    for k in range(5):
        incident=defaultdict(list)
        for z in signs:
            w=tet(z,k)
            assert walls[w]==(1 if k in (0,4) else 2)
            for h in faces(w,3): incident[h].append(z)
        assert len(incident)==32 and all(len(p)==2 for p in incident.values())
        assert all(sum(z)%2!=sum(y)%2 for z,y in incident.values())
        assert all(len({y for h,L in incident.items() if z in L for y in L if y!=z})==4 for z in signs)
        touched=set()
        def axis(h): return next(iter(set(range(4))-{x[1] for x in h}))
        # One example of whole shared-label replacement. The fresh event may also repeat a value.
        old={h:axis(h)-3 for h in incident}
        fresh={h:3-axis(h) for h in incident}
        live=old.copy()
        record={}
        for z in signs:
            if sum(z)%2: continue
            block=set(faces(tet(z,k),3))
            assert touched.isdisjoint(block) and len(block)==4
            touched.update(block)
            for h in block: record[h],live[h]=live[h],fresh[h]
        assert touched==set(incident) and record==old and live==fresh
        for z in signs:
            assert len({live[h] for h in faces(tet(z,k),3)})==4
        assert all(h in triangles for h in incident if mixed(h))
        cuts.append(dict(bottom_vertices_per_tetra=k,mixed_faces=sum(map(mixed,incident)),
                         owners=8,unique_shared_faces=len(touched)))
    return dict(simplices=len(S),boundary_walls=len(bd),interior_walls=len(walls)-len(bd),
                ring_order_histogram=dict(hist),max_trace_error=err,cuts=cuts)

a=2.5273
ev=pi*2.3219**4/24
def vol(r,sign):
    alpha=(1+3*r*r)/4
    return [sqrt(k*alpha+sign*d)*a**4/96/ev for k,d in [(8,3),(12,7)]]

def bounds():
    out={}
    for branch,sign in [('Euclidean',-1),('Lorentzian',1)]:
        v={r:vol(r,sign) for r in [1,3,5,7]}
        out[branch]=dict(volumes_41_32=v,conditional_0906_bound_5=.906/min(v[5]),
                  **{f's{i}_over_s{j}_ceiling':max(u/w for u,w in zip(v[j],v[i]))
                     for i,j in [(5,3),(3,1)]})
    return out

def proxy(r,k4,y,x):
    d={1:0.,3:.326138328034,5:.5849849021308499}[r]
    s=k4+(d-2*r*log(2)*y)/(1+x)
    out=dict(r=r,k4=k4,N0_over_N41=y,N32_over_N41=x,action_per_piece=s)
    for name,sgn in [('E',-1),('L',1)]:
        a1,a2=vol(r,sgn)
        out[name]=s*(1+x)/(a1+x*a2)
    return out

def archived(root):
    out={'October_inputs_from_note':[proxy(1,.906,.175,1.33)]}
    for r,tag in [(3,'Fresh16k'),(3,'Grown32k'),(5,'Fresh16kFrozen'),(5,'Grown32k')]:
        name=f'ordinary{r}_{tag}01'
        path=root/name/'measurement'/'profiles.jsonl'
        with path.open('rb') as f:
            n=sum(line.endswith(b'\n') for line in f)
            f.seek(0)
            subs=[json.loads(line) for j,line in enumerate(f) if n//2<=j<n and (j-n//2)%50==0]
        def mean_ratio(j,key):
            return fsum(s['slots'][j][key]/s['slots'][j]['N41'] for s in subs)/len(subs)
        out[name]=[proxy(r,subs[-1]['k4'],mean_ratio(j,'N0'),mean_ratio(j,'N32'))
                   for j in range(len(subs[0]['slots']))]
    return out

if __name__=='__main__':
    results=dict(slab=slab(),bounds=bounds())
    if '--math-only' not in sys.argv: results['action_proxies']=archived(Path('C:/cdt_phase_test'))
    print(json.dumps(results,indent=2))
