from pathlib import Path
import sympy as sp,itertools,json
here=Path(__file__).resolve().parent
rows=json.loads(sorted(here.glob('small_5_*.json'))[-1].read_text())
a,b,c,d=xx=sp.symbols('a b c d')
def det(row):
    M=sp.zeros(5)
    for (i,j),v in zip(itertools.combinations(range(5),2),row['q']):
        M[i,j]=M[j,i]=v if v>=0 else xx[-v-2]
    P=(-sp.ones(4,1)).row_join(sp.eye(4));t=sp.Matrix(row['ticks'][:4])
    H=-P*M*P.T
    return H.det(method='domain-ge').expand(),(H+2*t*t.T).det(method='domain-ge').expand()
if __name__=='__main__':
    y,z=zip(*(det(v) for v in rows))
    g=sp.groebner(y,*xx)
    print('length',len(g),'zero_dim',g.is_zero_dimensional)
    for e in g:print(sp.factor(e))
    for x in z:print('rem',sp.factor(g.reduce(x)[1]))
