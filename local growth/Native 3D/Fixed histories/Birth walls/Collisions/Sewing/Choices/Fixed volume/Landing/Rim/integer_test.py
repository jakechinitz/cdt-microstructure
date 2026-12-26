"""Necessary condition only. Each missing squared spatial length in a class
is that of a signed sum of at most T unit tetrahedral vectors.
Check rank exactly and exclude zero Euclidean determinant."""
from pairs_test import *
import numpy as np
from functools import lru_cache
import datetime
@lru_cache(None)
def allowed(t):
    return sorted({3*(4*sum(x*x for x in d)-sum(d)**2) for d in itertools.product(range(-t,t+1),repeat=4) if sum(map(abs,d))<=t})
def H(z,X):
    M=sp.zeros(5)
    for (a,b),f,t,k in zip(itertools.combinations(range(5),2),z['nineQ'],z['ticks'],z['free']):
        M[a,b]=M[b,a]=X[f] if k else int(f)-t*t
    P=(-sp.ones(4,1)).row_join(sp.eye(4))
    return -P*M*P.T
def tests():
    data,X,old=dataset()
    times={X[f]:t for z in data for f,t,k in zip(z['nineQ'],z['ticks'],z['free']) if k}
    checks=[]
    for i,z in enumerate(data):
        G=H(z,X)
        s=sp.sympify(z['det'])
        t=sp.Matrix(z['ticks'][:4]);e=(G+2*t*t.T).det(method='domain-ge').expand()
        checks.append((s,e))
        assert (s-G.det(method='domain-ge')).expand()==0
    return data,X,times,checks
def run():
    data,X,times,checks=tests()
    A=[X[q] for q in (18,28,34,36)]
    B=[X[q] for q in (25,37,45,49)]
    C=[X[q] for q in (26.666667,36.25,39.666667)]
    log=[]
    def screen(group,idx,vals):
        rows=np.array(vals,dtype=np.int64).reshape(-1,len(group))
        for k in idx:
            if not len(rows):break
            for j,poly in enumerate(checks[k]):
                assert poly.free_symbols<=set(group)
                # absolute expansion bound for exact int64 evaluation
                lim=sum(abs(int(c))*int(np.prod([int(max(allowed(times[v])))**a for v,a in zip(group,m)],dtype=object)) for m,c in sp.Poly(poly,*group).terms())
                assert lim<2**63
                test=sp.lambdify(group,poly,'numpy')
                result=np.broadcast_to(test(*rows.T),(len(rows),))
                rows=rows[result>0 if j else result==0]
            print(k,len(rows),flush=True)
            log.append([k,len(rows)])
        return rows
    def choices(L):
        return list(itertools.product(*(allowed(times[v]) for v in L)))
    left=screen(A,[1,3,7],choices(A))
    right=screen(B,[2,6,12,16],choices(B))
    center=choices(C)
    pairs=[]
    for group,base,idx in [(A,left,[14,15,13,4,8,9]),(B,right,[19,18,17,5,10,11])]:
        q=np.array(center)
        p=np.concatenate([np.repeat(base,len(q),axis=0),np.tile(q,(len(base),1))],axis=1)
        rs=screen(group+C,idx,p)
        options={}
        for r in rs.tolist():options.setdefault(tuple(r[-3:]),[]).append(r[:4])
        pairs.append(options)
    overlap=set(pairs[0])&set(pairs[1]);print('overlap',len(overlap))
    final=[]
    for c in overlap:
        for a,b in itertools.product(pairs[0][c],pairs[1][c]):
            D0=dict(zip(A+B+C,a+b+list(c)))
            if all(H(z,X).subs(D0).is_positive_semidefinite for z in data):final.append([a,b,c])
    print('PSD',len(final),final[:4])
    out=dict(labels=[str(t) for t in A+B+C],allowed={k:allowed(k) for k in range(3,8)},log=log,overlap=len(overlap),psd=final)
    with (here/datetime.datetime.now().strftime('integer_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(out,f,indent=1)
if __name__=='__main__':run()
