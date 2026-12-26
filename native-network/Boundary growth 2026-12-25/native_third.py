"""One more growth step from EVERY 30-cell shape reached by two balanced joins."""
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
r=np.loadtxt('native_edges.csv',delimiter=',',skiprows=1,dtype=int)
start=r[(r[:,0]==1)&(r[:,1]==0),2]
assert len(start)==1
parents=r[(r[:,0]==1)&(r[:,1]==start[0]),2]
dest={}; Reps=[]; A=[]; edges=[]
def bend(a):return g.base(a,-1,-1)[3]-len(a)
for k,i in enumerate(parents):
    s=W[i-20].astype(np.int64); kk,ai=quick(s)
    assert np.array_equal(kk,keys[i-20]) and ai==aut[i] and bend(s)==10
    acts=Counter()
    for f in range(len(s)):
        b=g.join(s,f)
        for m in g.swaps(b)[1]:
            l,r0,_,_=m
            if l>=len(s) or r0<len(s) or l==f:continue
            t=g.change(b,m)
            if bend(t)!=10:continue
            code,aj=quick(t);key=code.tobytes()
            if key not in dest:
                dest[key]=len(A);A.append(aj);Reps.append(t)
            j=dest[key];assert A[j]==aj
            acts[f,l,j]+=1
    diff=[(f,l,j,v,acts[l,f,j]) for (f,l,j),v in acts.items() if acts[l,f,j]!=v]
    if diff:print("asym",len(diff),diff[:4],flush=True)
    hits=Counter()
    for (f,l,j),v in acts.items():
        hits[j]+=v
    for j,n in hits.items():edges.append([i,j,n,A[j]])
    print(k,i,sum(hits.values()),len(hits),len(dest),flush=True)
np.savetxt('native_third.csv',edges,fmt='%d',delimiter=',',header='parent,child,ordered_count,aut_child',comments='')
np.savez_compressed('native_40.npz',W=np.array(Reps,dtype=np.int8),aut=A)
