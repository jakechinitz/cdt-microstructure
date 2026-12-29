"""Standalone integer clock check. No scientific packages, tolerances or optimizers."""
from itertools import combinations
from pathlib import Path
from functools import lru_cache
import csv
def det(t):
    if len(t)==1:return t[0][0]
    return sum((-1)**i*v*det([r[:i]+r[i+1:] for r in t[1:]]) for i,v in enumerate(t[0]) if v)
@lru_cache(None)
def adj(sig):
    D=[[0]*5 for _ in range(5)]
    for (i,j),s in zip(combinations(range(5),2),sig):D[i][j]=D[j][i]=-1 if s else 1
    M=[[D[0][i]+D[0][j]-D[i][j] for i in range(1,5)] for j in range(1,5)]
    assert det(M)<0
    return [[(-1)**(i+j)*det([r[:i]+r[i+1:] for r in M[:j]+M[j+1:]]) for j in range(4)] for i in range(4)]
def verify(stem):
    rows=[list(map(int,r.split())) for r in open(stem+'.txt')]
    w=[[0]+list(map(int,r.split())) for r in open(stem+'.wind')]
    assert len(rows)==len(w)
    vv=sorted(set(x for r in rows for x in r[:5]))
    ed=sorted(set(tuple(sorted(e)) for r in rows for e in combinations(r[:5],2)))
    quad=Path(stem+'_quadratic.txt').exists()
    den,*a=map(int,Path(stem+('_quadratic.txt' if quad else '_exact.txt')).read_text().split())
    assert den>0 and len(a)==len(vv)+quad*len(ed)
    val=dict(zip(vv,a));coeff=dict(zip(ed,a[len(vv):]));arrows={};edge_delta={};count=0
    for p,jumps in zip(rows,w):
        h=[val[i]+j*den for i,j in zip(p,jumps)]
        for (i,j),s in zip(combinations(range(5),2),p[5:]):
            x,y=p[i],p[j];k=(x,y) if x<y else (y,x)
            ori=1 if x<y else -1
            assert arrows.setdefault(k,ori*s)==ori*s
            z=ori*(h[j]-h[i])
            assert edge_delta.setdefault(k,z)==z
        J=adj(tuple(p[5:]))
        for k in range(5 if quad else 1):
            t=[x+coeff.get(tuple(sorted((p[k],y))),0) for x,y in zip(h,p)]
            g=[z-t[0] for z in t[1:]]
            assert sum(g[i]*g[j]*J[i][j] for i in range(4) for j in range(4))>0
            assert any(p[5:])
            assert all(s*(t[j]-t[i])>0 for (i,j),s in zip(combinations(range(5),2),p[5:]) if s)
            count+=1
    return dict(stem=stem,pieces=len(rows),type='quadratic' if quad else 'affine',integer_checks=count)
if __name__=='__main__':
    rows=[verify(r['stem']) for p in sorted(Path().glob('audit512_*.csv')) for r in csv.DictReader(p.open())]
    assert len(rows)==18
    print('verified clocks',len(rows),'quadratic',sum(q['type']=='quadratic' for q in rows),'gradient checks',sum(q['integer_checks'] for q in rows))
    if not Path('certified.csv').exists():
        with open('certified.csv','x',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
