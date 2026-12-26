"""Exact coefficient comparison of transported face constraints.
Coefficients of commutator on class indicator. Columns for nearby swaps and
coupled pairs, source state and final class fixed. Independent scalar strengths.
"""
from event_graph import *
import sympy as sp
from itertools import combinations_with_replacement
def weights(S,L,D):
    cache={k:data(g) for k,g in S.items()}
    for i in S:
        for m in L[i]+D[i]:
            m.pmap=perm(m.p)
            a=cache[i][0];b=cache[m.dest][0][m.pmap,:][:,m.pmap]
            cols=[4*k+r for k,r in m.c]
            m.raw=(4//len(cols))*a[:,cols].sum(1)*2
            m.sym=(4//len(cols))*(a[:,cols]+b[:,cols]).sum(1)
            m.local=(48//len(cols))*np.array([int(k in m.c or pair(S[i],k) in m.c) for k in ports])
            m.cell=np.repeat([int(x in support(S[i],m.c)) for x in range(20)],4)
            m.kind=0 if len(cols)==2 else m.n
            m.branch=0 if len(cols)==2 else 1 if m.n==1 else 2
    return cache
def sums(i,target,lib,style,types,k,diag=False):
    W=lambda u:getattr(u,style)
    R=np.zeros((k,k,80,80),dtype=np.int64)
    def response(j):
        z=np.zeros((k,80),dtype=np.int64)
        for t in lib[j]:
            n=int(j==target)-int(t.dest==target)
            if n:z[types(t)]+=n*W(t)
        return z
    r={j:response(j) for j in lib}
    for u in lib[i]:
        a=types(u)
        y=r[i]-r[u.dest][:,u.pmap]
        R[a]+=W(u)[None,:,None]*y[:,None,:]
    R=R-R.swapaxes(-1,-2)
    return np.stack([R[a,b]+(R[b,a] if a!=b else 0) for a,b in combinations_with_replacement(range(k),2)],axis=-1)
def addrows(basis,block,meta,mons):
    old=len(basis)
    rr=np.unique(block[:40,:40].reshape(-1,len(mons)),axis=0)
    mat=sp.Matrix([v[0] for v in basis]+rr.tolist()).T
    piv=mat.to_DM().rref()[1]
    for idx in piv:
        if idx<old:continue
        row=rr[idx-old]
        if not any(row):continue
        if sp.Matrix([x[0] for x in basis]+[list(map(int,row))]).rank()>len(basis):
            a,b=next(zip(*np.where((block[:40,:40]==row).all(axis=2))))
            basis.append((list(map(int,row)),(*meta,int(a),int(b))))
            if len(basis)==len(mons):break
def check(S,L,D,cache,style='sym',types=lambda u:u.kind,k=3,source=None,verbose=True):
    lib={i:L[i]+D[i] for i in S}
    mons=list(combinations_with_replacement(range(k),2))
    rows=[]
    for i in ([source] if source else S):
        dest={z.dest for t in lib[i] for z in lib[t.dest]}
        ban={i,*(t.dest for t in lib[i])}
        for j in sorted(dest-ban):
            if cache[j][2]==cache[i][2]:continue
            A=sums(i,j,lib,style,types,k)
            addrows(rows,A,(i,j),mons)
            if len(rows)==len(mons):break
        if len(rows)==len(mons):break
    T=sp.Matrix([z[0] for z in rows])
    print('remote targets, source',source,'clock',style,'monomials',mons,'rank',len(rows),'kernel',[list(z) for z in T.nullspace()])
    if verbose:print('rows and (source, target, clock1, clock2)',rows)
    return rows
def run():
    S,L=start();D=makepair(S,L);cache=weights(S,L,D)
    lib={i:L[i]+D[i] for i in S}
    for style in ['raw','sym','local','cell']:
        z=sums(1,4,lib,style,lambda m:m.kind,3)
        print('1->4, kinetic only, clocks 4 6, scale 48^2 for face',style,z[4,6])
        if style=='raw':assert z[4,6,0]==170*16
        if style=='sym':assert z[4,6,0]==865*4
        check(S,L,D,cache,style,source=1)
        check(S,L,D,cache,style,verbose=False)
if __name__=='__main__':run()
