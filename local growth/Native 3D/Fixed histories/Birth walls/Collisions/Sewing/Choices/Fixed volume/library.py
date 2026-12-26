"""Physical volumes from exact Gram determinants. Rebuild the existing catalog."""
import sys,json,math,gc
from pathlib import Path
from collections import Counter
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from isolate import History,o,pairs,engine,fix,Q,aggregate,evaluate,classes,shape,datetime
from run import checkhalf,Block
from functools import lru_cache
from itertools import permutations,combinations
import numpy as np
import sympy as sp
pairs.ext=engine.length=fix
regs=(0,1,2,3,4)
lengths=[Q(4,3),Q(3,4)]
def gram(h,x):
    v=[fix(i,x) for i in h]
    return sp.Matrix([[sp.Rational((v[i]+v[j]-fix(abs(h[i]-h[j]),x)/1)/2) for j in range(1,5)] for i in range(1,5)])
@lru_cache(None)
def term(h,x):
    # 24 congruent ordinary simplices make one regular site's unit of four-volume.
    r=sp.factor(gram(h,x).det()/gram(regs,x).det())
    assert r.is_Rational and r>0
    w=int(r.p*r.q)
    k=math.prod(i for i,e in sp.factorint(w).items() if e%2)
    c=sp.Rational(math.isqrt(w//k),24*r.q)
    assert c*c*k*576==r
    return int(k),c
def profile(h,x):
    # Lorentzian spatial section at half ticks, not the Euclidean conditioning variable.
    _,_,_,vol,grad,_=shape(h,x)
    base=shape(regs,x)[3]
    return np.array([sum(4*max(0.,j+.5-u)**3/math.prod(v-u for v in h if u!=v) for u in h)*vol*math.sqrt(grad)/(24*base) for j in range(h[-1])])
def collect(n,B,mult,key,L):
    m=n+len(B)
    b=Block(n,B,L+5)
    w=b.w;t=b.t
    assert b.end<=L
    half=checkhalf(b,L)
    ag=aggregate(w,L)
    assert half==ag[0]
    G=Counter((t[f[0]],tuple(t[y]-t[f[0]] for y in f)) for f,p in w.P if t[f[0]]<L)
    assert all(h==regs for (j,h) in G if j>=L-4 or j<4)
    a=dict(label=key,n=n,m=m,placement=mult,end=b.end,L=L,logcount=math.log(mult)+1.5*math.log(m/n),rules=[])
    for x in lengths:
        r=evaluate(ag,x);V=Counter();P=np.zeros(L+3)
        for h,count in half.items():
            k,c=term(h,x);V[k]+=c*count
        v=math.fsum(float(c)*math.sqrt(k) for k,c in V.items())
        assert abs(v*24*shape(regs,x)[2]-r['V4'])<1.e-7
        for (j,h),amount in G.items():P[j:j+h[-1]]+=profile(h,x)*amount
        # Trim dispersion tails of 1.5 ticks at each seam by including half of
        # the central integer interval from each end. See below for sampling.
        assert max(abs(P[3:5]-n**3))<1e-7 and abs(P[L-1]-m**3)<1e-7
        assert abs(P[1]-.5*n**3)<1e-7 and abs(P[-2]-.5*m**3)<1e-7
        # sample j+1.5 for j=0..L, half at each seam
        P=P[1:L+2];P[0]*=2;P[-1]*=2
        a['rules'].append(dict(q=str(x),A=r['angular'],V=v,coeff={str(k):str(c) for k,c in V.items()},profile=P.tolist()))
    return a
def build(L=34):
    rows=[]
    cases=[(4,[o],64,'45'),(5,[o],125,'56')]+[(4,[o,(*d[:3],8)],64*v//(2 if any(d) else 1),''.join(map(str,d))) for d,v in sorted(classes(4).items())]
    out=root/datetime.now().strftime('library_%Y%m%d_%H%M%S.jsonl')
    print(out,flush=True)
    with out.open('x') as f:
        for case in cases:
            r=collect(*case,L);gc.collect()
            print(r['label'],r['end'],[(round(z['A'],4),round(z['V'],4)) for z in r['rules']],flush=True)
            print(json.dumps(r),file=f,flush=True)
def load():
    f=sorted(root.glob('library_*.jsonl'))[-1]
    rows=list(map(json.loads,f.read_text().splitlines()))
    assert len(rows)==10
    return rows
if __name__=='__main__':build()
