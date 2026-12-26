"""Audit canonical representatives and repeat all third moves with A/B swapped."""
from pathlib import Path
from collections import Counter
import sys,os,numpy as np
here=Path(__file__).resolve().parent
where=(here/'../Native network independent review 2026-12-24/capacity/screen11').resolve()
os.chdir(where);sys.path.insert(0,str(where))
import generate as g
from fast import quick
os.chdir(here)
d=np.load(where/'energy/active/base.npz')
W=d['W']; keys=d['K'];aut=d['aut']
r=np.loadtxt('native_third.csv',delimiter=',',skiprows=1,dtype=int)
t=np.load('native_40.npz')
lookup={};full=set()
def key(s):return quick(s)[0].tobytes()
def flip(s):
    t=np.full_like(s,-1)
    for l,(b,h) in enumerate(s):t[b*4+g.G[h,l%4]]=l//4,g.P.index(tuple(g.I[h]))
    assert t.min()>=0
    return t
for j,s in enumerate(t['W'].astype(np.int64)):
    k,a=g.canon(s);v,e,n,m=g.base(s,-1,-1)
    assert (n,m)==(50,90) and g.valid(v) and a==t['aut'][j]
    assert all(len(set(x))==4 for x in s[:,0].reshape(-1,4))
    assert key(flip(s))==key(s)
    lookup[key(s)]=j;full.add(k.tobytes())
assert len(full)==len(lookup)==4540
print('all 4540 pass',flush=True)
out=[]
for i in np.unique(r[:,0]):
    s=flip(W[i-20].astype(np.int64));assert key(s)==keys[i-20].tobytes()
    acts=Counter()
    for f in range(len(s)):
        b=g.join(s,f)
        for z in g.swaps(b)[1]:
            l,h,_,_=z
            if l>=len(s) or h<len(s) or l==f:continue
            y=g.change(b,z)
            if g.base(y,-1,-1)[3]!=90:continue
            j=lookup.get(key(y),-1)
            acts[f,l,j]+=1
    cnt=Counter();paired=Counter();multi=Counter();asym=Counter()
    for (f,l,j),v in acts.items():
        cnt[j]+=v
        if f<l:paired[j]+=min(v,acts[l,f,j])
        if v>acts[l,f,j]:asym[j]+=v-acts[l,f,j]
        if f<l or (l,f,j) not in acts:multi[j]+=1
    a=Counter({j:f for x,j,f,_ in r if x==i})
    print(i,sum(cnt.values()),sum((cnt-a).values()),sum((a-cnt).values()),sum(asym.values()),cnt[-1],flush=True)
    for j in cnt:out.append((i,j,cnt[j],paired[j],asym[j],multi[j]))
np.savetxt('native_audit.csv',out,fmt='%d',delimiter=',',header='parent,child,flipped_count,paired,unmatched,sites',comments='')
