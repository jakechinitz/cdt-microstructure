"""Enumerate actual ports, canonicalize outputs, and cross-check against the archived raw joins."""
from pathlib import Path
import os,sys
from collections import Counter,defaultdict
import numpy as np
here=Path(__file__).resolve().parent
where=(here/'../Native network independent review 2026-12-24/capacity/screen11').resolve()
os.chdir(where)
sys.path.insert(0,str(where))
import generate as g
from fast import quick
os.chdir(here)
d=np.load(where/'energy/active/base.npz')
def key(a):return quick(a)[0].tobytes()
def bend(a):return g.base(a,-1,-1)[3]-len(a)
S=[g.seed,g.join(g.seed,0)]
ids={key(S[1]):1}
i=1
while i<len(S):
    for m in g.swaps(S[i])[1]:
        a=g.change(S[i],m); k=key(a)
        if k not in ids:ids[k]=len(S);S.append(a)
    i+=1
assert len(S)==20
print('20 matches',np.array_equal([quick(s)[1] for s in S], d['aut'][:20]),flush=True)
assert np.array_equal([bend(s) for s in S],d['X'][:20])
assert np.array_equal([quick(s)[1] for s in S],d['aut'][:20])
ids.update({a.tobytes():i+20 for i,a in enumerate(d['K'])})
assert len(ids)==49071
for i,s in enumerate(S[1:],1):
    sw=Counter(ids[key(g.change(s,m))] for m in g.swaps(s)[1]);sw.pop(i,None)
    assert sw=={**{b:u for a,b,u,v in d['sw'] if a==i},**{a:v for a,b,u,v in d['sw'] if b==i}}
rows=[]
for i,s in enumerate(S):
    raw=Counter(); acts=defaultdict(Counter)
    for f in range(len(s)):
        b=g.join(s,f); raw[ids[key(b)]]+=1
        assert bend(b)==bend(s)+4
        for m in g.swaps(b)[1]:
            l,r,_,_=m
            if l>=len(s) or r<len(s) or l==f:continue
            t=g.change(b,m)
            if bend(t)!=bend(s):continue
            j=ids[key(t)]
            acts[min(l,f),max(l,f)][f,j]+=1
    assert raw=={b:u for a,b,u,v in d['joins'] if a==i}
    sym=all(c==Counter({(x,j):n for (f,j),n in c.items() for x in [b if f==a else a]}) for (a,b),c in acts.items())
    print(i, 'raw',sum(raw.values()),'balanced pairs',len(acts),'multiplicity',Counter(sum(c.values()) for c in acts.values()),'exchange',sym,flush=True)
    for j,f in raw.items():rows.append((0,i,j,f))
    bal=Counter()
    for c in acts.values():
        for (f,j),n in c.items():bal[j]+=n
    for j,f in bal.items():rows.append((1,i,j,f))
np.savetxt('native_edges.csv',rows,fmt='%d',delimiter=',',header='composite,source,target,ordered_count',comments='')
