"""Independent integer check of the affine obstruction certificate. Standard library only."""
import csv,sys
from itertools import combinations
from collections import Counter
def verify(stem):
    parts=[list(map(int,r.split())) for r in open(stem+'.txt')]
    winds=[[0]+list(map(int,r.split())) for r in open(stem+'.wind')]
    assert len(parts)==len(winds)
    edges={}
    for p,w in zip(parts,winds):
        for (i,j),s in zip(combinations(range(5),2),p[5:]):
            v=(s,w[j]-w[i]);assert edges.setdefault((p[i],p[j]),v)==v
            assert edges.setdefault((p[j],p[i]),(-v[0],-v[1]))==(-v[0],-v[1])
    a=Counter();nc=nt=pieces=offset=0
    for row in list(csv.reader(open(stem+'_proof.csv')))[1:]:
        n,k,*b=map(int,row)
        assert n>0 and len(b)==5 and sum(b)==0 and any(b)
        p=parts[k];w=winds[k]
        # Squared norm is -b^T D b/2. A future arrow has negative inner product with b.
        D=[[0]*5 for _ in range(5)]
        for (i,j),s in zip(combinations(range(5),2),p[5:]):D[i][j]=D[j][i]=-1 if s else 1
        db=[sum(x*y for x,y in zip(v,b)) for v in D]
        z=sum(x*y for x,y in zip(db,b))
        assert z>=0
        for (i,j),s in zip(combinations(range(5),2),p[5:]):
            if s:assert s*(db[j]-db[i])>0
        assert any(p[5:])
        nt+=int(z>0);nc+=int(z==0);pieces+=1
        for x,y,f in zip(p,b,w):
            a[x]+=n*y;offset+=n*y*f
    assert pieces and not any(a.values()) and offset<=0
    print(stem,'timelike',nt,'null',nc,'residual',offset)
if __name__=='__main__':
    for stem in sys.argv[1:]:verify(stem)
