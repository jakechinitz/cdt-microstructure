import sys;sys.path.insert(0,'/tmp/vol')
from prof import *
for f in sys.argv[1:]:
    a=np.loadtxt(f,dtype=np.int64);ids={v:i for i,v in enumerate(np.unique(a[:,:5]))}
    b=a.copy();b[:,:5]=np.vectorize(ids.get)(a[:,:5]);V,S,R=prof(b.astype('<i2').copy())
    E=set()
    for r in b[:,:5]:
        for i in range(5):
            for j in range(i):E.add((min(r[i],r[j]),max(r[i],r[j])))
    # five-dimensional closed manifold count: chi of S3xS1 must be 0
    from itertools import combinations
    n=[len({tuple(sorted(c)) for r in b[:,:5].tolist() for c in combinations(r,k)}) for k in range(1,6)]
    print(f,'layers',V,'space cells',S,'rest',R,'| euler',n[0]-n[1]+n[2]-n[3]+n[4],'| A %.2f'%amp(V))
