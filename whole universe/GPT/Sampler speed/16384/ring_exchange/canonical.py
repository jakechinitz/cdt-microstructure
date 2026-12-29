"""Candidates from a deterministic catalogue on the labelled graph."""
from compact import *
import inspect
# Re-sort every local simplex, including its vertex order, independently of engine storage.
def catalogue(A,d,S,x):
 A=sorted(tuple(sorted(a)) for a in A)
 seen=set()
 for f,l,I,H,F in belts(A,d,S,x,0):
    key=frozenset(H[i] for i in I)
    if key in seen:continue
    seen.add(key)
    yield f,l,I,H,F
if __name__=='__main__':
 for t in times[:2]:
    _,A,d,S,D=load(t);x=max(D,key=D.get)
    out=''
    R=sorted(catalogue(A,d,S,x),key=lambda r:r[0]-r[1])
    print(t,len(R),[r[:2] for r in R[:8]],flush=True)
    for f,l,I,H,F in R:
        out+=f'{x} {f} {l}\n'
        for k in sorted(I):out+=' '.join(map(str,sorted(H[k])))+'\n'
        for p in sorted(map(sorted,F)):out+=' '.join(map(str,p))+'\n'
    save(home/str(t)/'canon.txt',out.encode())
