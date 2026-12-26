"""Coarse comparison. Exact tensor factor analysis, using the original cell
addresses as regions. Test the supplied finite shape graphs independently.
"""
from size_kernel import flat,saved,edge_data,drop,Q,exact_bends,beta,base
import numpy as np
from scipy.sparse import csr_matrix,diags
from scipy.sparse.linalg import eigsh
from collections import Counter
import tarfile
assert __debug__
h=39.6353/800
def shape():
    with tarfile.open(base/'exact small webs/web_lists.tgz','r:gz') as f:
        rows=[v.decode().split() for v in f.extractfile('g3x3x3').readlines() if v.endswith(b'\n')]
    N=len(rows)
    d=np.zeros(N)
    inside=np.zeros(N)
    b=np.array([float(z[1]) for z in rows])
    m=[dict(tuple(map(int,a.split(':'))) for a in z[5:]) for z in rows]
    edges=[]
    for i,row in enumerate(rows):
        assert int(row[0])==i
        for j,v in m[i].items():
            if j==i:continue
            d[i]+=v
            if j<N:
                u=m[j].get(i,0)
                assert v*int(rows[j][2])==u*int(row[2])
                inside[i]+=v
                edges.append((i,j,(u*v)**.5))
    ii,jj,vv=zip(*edges)
    A=csr_matrix((vv,(ii,jj)),shape=(N,N))
    assert not (A-A.T).nnz
    print('archived 54 host shape graph, nodes, boundary nodes',N,sum(d!=inside))
    print('t, boundary diagonal, E, required number of plus choices (108), nearest integer total residual, lower bound on worst local residual')
    for t in (.0719,.514,1.4):
        for deg,label in [(d,'kept'),(inside,'omitted')]:
            H=diags(t*deg-beta*b)-t*A
            vals,U=eigsh(H,which='SA',k=1,v0=np.ones(N),tol=1e-12)
            E=vals[0]
            assert np.linalg.norm(H@U[:,0]-E*U[:,0])<1e-8
            l,r=np.linalg.eigvalsh([[-h,h],[h,E-h]])
            k=-108*l/(r-l)
            nearest=max(0,min(108,round(k)))
            # One minority sign already gives an endpoint weight 1/6.
            # Include the possibility that there are no minority signs.
            margin=min(k,108-k)/54
            bound=(r-l)*min(margin,1/6-margin)
            assert bound>0
            print(t,label,*[round(float(v),9) for v in [E,k,abs(108*l+nearest*(r-l)),bound]])
def test(key):
    w=flat(3) if key=='flat54' else saved(key)
    a,r=edge_data(w)
    N=len(w)//2
    b=exact_bends(w)
    W=[{} for _ in b]
    for i,rim in enumerate(r):
        v=drop(a,rim,style='parent')
        assert sum(v.values())==1
        for c,x in v.items():W[c][i]=x
    assert all(sum(z.values())==2 for z in W)
    print(key,'parent rows sum to 2, columns to 1. Nonzero parent bends',sum(v!=0 for v in b),
          'too large at E=2h',sum(abs(float(v))*beta>2*np.sqrt(2)*h for v in b))
    if key!='flat54':return
    E=2*h
    assert all(W[e[0]][i]==W[e[2]][i]==Q(1,6) for i,e in enumerate(w))
    assert all((36*x).denominator==1 for row in W for x in row.values())
    K=np.array([[-h,h],[h,E-h]])
    ev,U=np.linalg.eigh(K)
    assert np.allclose(ev,[-h*np.sqrt(2),h*np.sqrt(2)])
    plus=[int(e[1]<2) for e in w]
    assert sum(plus)==N
    assert all(sum(x for i,x in row.items() if plus[i])==1 for row in W)
    residual=max(abs(sum(float(x)*ev[plus[i]] for i,x in row.items())) for row in W)
    print('E=2h parent test, h, E, max residual, mean occupied faces',h,E,residual,sum(U[1,j]**2 for j in plus))
    assert residual<1e-12
    # For a random-looking split with 54 of each sign, total still vanishes.
    alt=[int(i<N) for i in range(2*N)]
    residuals=[sum(float(x)*ev[alt[i]] for i,x in row.items()) for row in W]
    print('first half plus test, total, worst region',sum(residuals),max(map(abs,residuals)))
    assert abs(sum(residuals))<1e-12 and max(map(abs,residuals))>.01
if __name__=='__main__':
    for k in ('flat54','a5','a8','g1'):test(k)
    shape()
