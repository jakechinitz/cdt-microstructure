"""Construct two explicit closed width walks. No weighting by placement here."""
from library import *
def delayed(lag):
    R=load()
    for k in (2,3,4):
        if lag<k:break
        for f in sorted(root.glob('delays_*/rank%d.json'%k),reverse=True):
            rows=list(map(json.loads,(f.parent/'extra.jsonl').read_text().splitlines()))
            if any(a['label'].startswith('lag%d_'%k) for a in rows):break
        else:raise ValueError(k)
        R+=rows
    return R
def mat(R,j):
    names=['wait4','wait5','wait6']+[r['label'] for r in R]
    cols=[{'1':n**3} for n in (4,5,6)]+[a['rules'][j]['coeff'] for a in R]
    labels=sorted(set().union(*cols),key=int)
    X=sp.Matrix([[1]*3+[r['L'] for r in R]]+[[sp.Rational(z.get(i,0)) for z in cols] for i in labels])
    A=sp.Matrix([[0.]*3+[a['rules'][j]['A'] for a in R]])
    return names,labels,X,A
def test(R,j):
    names,labels,X,A=mat(R,j)
    K=sp.Matrix.hstack(*X.nullspace())
    act=A*K
    bad=[k for k,t in enumerate(act) if abs(t)>1e-7]
    print('columns rank angular',X.cols,X.rank(),bad)
    if not bad:return
    k=bad[0]
    if K[3,k]:
        print('A/45',act[k]/K[3,k],'residual',max(abs(t) for t in act-act[k]*K[3,:]/K[3,k]))
    for i in range(X.cols):
        if K[i,k] and K[i,:]*K[3,k]==K[3,:]*K[i,k]:print(names[i],K[i,k]/K[3,k])
    # short integer lattice including a large penalty for nonzero volume residuals
    Z=sp.Matrix.vstack(*(a*sp.ilcm(*(int(t.q) for t in a)) for a in (X.row(i) for i in range(X.rows))))
    B=sp.eye(X.cols).row_join(Z.T*10**5)
    basis=B.lll(delta=sp.Rational(3,4))
    for x in basis.tolist():
        if any(x[X.cols:]):continue
        v=sp.Matrix(x[:X.cols])
        assert X*v==sp.zeros(X.rows,1)
        if abs((A*v)[0])<1e-7:continue
        print('witness',sum(abs(t) for t in v[3:]),(A*v)[0],{n:int(t) for n,t in zip(names,v) if t})
        return v
if __name__=='__main__':
    for lag in [2,3,4]:
        for j in [0,1]:test(delayed(lag),j)
