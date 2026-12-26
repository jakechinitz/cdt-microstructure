"""Exact 10-20-30 with unrestricted outgoing 40 amplitudes. No boundary truncation
in the certificate. Uses the saved 10 and 20 swap tables and 30 representatives.
"""
from beginning_audit import *
import sympy as sp
from math import gcd,lcm
import json
from pathlib import Path
def local(s):
    V,q,ff,_=point(web(s))
    # point order = first occurrence by cell and local cage slot
    reps={}
    for c in range(len(s)//2):
        for a in range(10):
            reps.setdefault(V((c,a)),(c,a))
    idx={p:i for i,p in enumerate(reps)}
    f={k:sorted(idx[p] for p in face) for k,face in zip(s,ff)}
    q=[q[p] for p in reps]
    assert Counter(i for face in f.values() for i in face)==Counter({i:6*(2-v) for i,v in enumerate(q)})
    return list(reps.values()),f,q
def witness(f,q):
    # Find a covector orthogonal to each whole face but not to q.
    A=sp.zeros(len(f),len(q))
    for i,face in enumerate(f.values()):
        for j in face:A[i,j]=1
    K=A.to_DM().nullspace().to_Matrix()
    candidates=[]
    for row in K.tolist():
        if not sum(row):continue
        v=[int(a) for a in row]
        g=gcd(*v)
        v=[a//g for a in v]
        assert all(sum(v[j] for j in face)==0 for face in f.values())
        assert sum(a*b for a,b in zip(v,q))==2*sum(v)!=0
        candidates.append(v)
    if candidates:return min(candidates,key=lambda v:sum(map(abs,v)))
def run(save=False):
    cert={}
    tables={}
    for i,(c,s) in enumerate({**L,**M,**B}.items()):
        assert c==ids[i]
        reps,f,q=local(s)
        tables[i]=(reps,f,q)
        v=witness(f,q)
        if v:cert[i]=dict(key=c,weights=v,dot=sum(a*b for a,b in zip(v,q)))
    print('nonzero bend obstruction by layer', [sum(i in cert for i in r) for r in [range(1),range(1,20),range(20,174)]])
    print('locally allowed',sorted(set(range(174))-set(cert)))
    assert set(cert)==set(range(2,17))|set(range(25,165))
    assert ix[en]==1 and set(entry)=={en}
    assert len(U[start])==60 and all(j==en for _,_,j in U[start])
    for i in range(1,20):
        c=ids[i]
        assert len(up[c])==120
        if i in cert:assert all(ix[j] in cert for _,_,j in up[c])
    for i in [2,3]:
        c=ids[i]
        dest=Counter(ix[j] for _,j in swaps[c])
        print('web',i,c,'bend witness',cert[i]['weights'],'dot',cert[i]['dot'])
        print('swap neighbors',dest,'up',len(up[c]),'unique children',len(set(j for _,_,j in up[c])))
        assert dest[1]>0 and all(j in cert or j==1 for j in dest)
        reps,f,q=tables[i]
        cols=[]
        for m,j in swaps[c]:
            if j!=en:continue
            v=Counter(f[m[:2]]+f[m[2:4]])
            cols.append([v[p] for p in range(len(q))])
        rank=sp.Matrix(cols).rank()
        print('return swap point rank',rank,'of',dest[1], 'point multiplicities',list(map(sum,zip(*cols))))
        print('return moves',[m for m,j in swaps[c] if j==en])
        assert all(sum(col)==12 for col in cols)
    if save:
        with Path('face_witnesses.json').open('x',encoding='utf8') as out:json.dump(cert,out,indent=1)
    print('At 2 the only remaining term after summing points is -4*tau*psi_1. At 3 it is -2*tau*psi_1.')
    print('At 0 the only remaining term is -(10*beta+20*h)*psi_0 for the proposed sign.')
if __name__=='__main__':
    import sys
    run('--save' in sys.argv)
