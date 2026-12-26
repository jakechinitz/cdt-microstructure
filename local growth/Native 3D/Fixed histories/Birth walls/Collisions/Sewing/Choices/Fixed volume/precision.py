"""Independent angular check using exact rational cosines times square roots."""
from identities import *
import mpmath as mp
mp.mp.dps=60
def real(x):return mp.mpf(str(x.p))/int(x.q)
@lru_cache(None)
def normals(h):
    G=gram(h,Q(4,3))
    B=(-sp.ones(1,4)).col_join(sp.eye(4))
    return B*G.inv()*B.T
def term_value(key):
    if key[0]=='h':
        a,b=key[1];ranks=(0,a,b)
        angle=2*mp.pi
    else:
        _,h,s=key
        i,j=sorted(set(range(5))-set(s));N=normals(h)
        angle=-mp.acos(-real(N[i,j])/mp.sqrt(real(N[i,i]*N[j,j])))
        ranks=tuple(h[a] for a in s)
    a,b,c=(sp.Rational(fix(j-i,Q(4,3))) for i,j in combinations(ranks,2))
    return angle*mp.sqrt(real(4*a*b-(a+b-c)**2))/4
if __name__=='__main__':
    fs=list(map(json.loads,sorted(root.glob('audits_*.jsonl'))[-1].read_text().splitlines()))
    R=delayed(4)[:len(fs)]
    names,terms,X,A=mat(R,0)
    K=sp.Matrix.hstack(*X.nullspace())
    Z=[features(f) for f in fs]
    labels=sorted(set().union(*Z))
    F=sp.Matrix([[0]*3+[a[k] for a in Z] for k in labels])
    val=mp.matrix([term_value(k)*mp.mpf('0.04593') for k in labels])
    def calc(v):return mp.fsum(a*real(b) for a,b in zip(val,v))
    err=max(abs(float(calc(F.col(k)))-float(A[k])) for k in range(F.cols))
    print('audited blocks',len(fs),'largest absolute difference',err)
    assert err<1e-8
    d=K[3,:]-K[4,:];v=F*K[:,9]/d[9]
    print('coefficient',calc(v))
    print('delta',12*calc(v),'angular factor',mp.exp(12*calc(v)))
