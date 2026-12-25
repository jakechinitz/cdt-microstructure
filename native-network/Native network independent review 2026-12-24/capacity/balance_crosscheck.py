"""Read saved endpoints, timing logs and test two signed finite constraints.
No new Monte Carlo draws. No archive extraction to disk.
"""
from pathlib import Path
from itertools import product
import tarfile,csv
from collections import Counter
from fractions import Fraction
from math import log
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.linalg import eigh_tridiagonal
from slide_minimum import flat,insert,analyse,audit,example,changed,meet
from geometry import bond,quotient
root=Path(__file__).resolve().parents[2]/'Native network toy 2026-12-23'
base=root/'growth by contents'
assert __debug__

def archived():
    with tarfile.open(base/'irregular space/irregular_data.tgz','r:gz') as f:
        print('Saved final state, sites, bend/site, largest vertex share %, distance, max, fraction >60, loops of length 4/site')
        for key in ['g1','g0','L1_5','L1_10','L1_20','L0_5','B1_2_.1','B1_2_.5','B1_2_2','B1_3_.5','B0_2_.1','B0_2_.5']:
            lines=f.extractfile(key).read().splitlines()
            n=int(lines[0])
            w=[bond(a,r,n+b,tuple(p)) for a,r,b,*p in [map(int,row.split()) for row in lines[1:]]]
            assert len(w)==4*n
            v,h,L,bad,pc=analyse(w)
            assert not bad and not pc and L=={4:v}
            V=quotient(w)[0]
            occ=Counter(V((a,j)) for a,j in product(range(2*n),range(10)))
            i,j=zip(*[(a,b) for a,r,b,s,fm in w])
            adj=csr_matrix((np.ones(len(w)),(i,j)),shape=(2*n,2*n))
            d=shortest_path(adj,directed=False,unweighted=True,method='D')
            assert np.isfinite(d).all()
            md=d.sum()/(2*n*(2*n-1))
            print(key,2*n,round(sum(h.values())/(2*n)-2,6),round(100*max(occ.values())/(20*n),5),round(md,5),int(d.max()),round((d>60).mean(),6),round(h.get(4,0)/(2*n),4),flush=True)
        g=f.extractfile('g1.txt').read().decode().splitlines()
        ds=[float(x.split('mean distance ')[1].split()[0]) for x in g]
        print('G held effective dimension upon first and last 2008-cell measurements',*[log(2008/508)/log(d/ds[1]) for d in ds[-2:]])

def timing():
    paths=sorted((root/'swap timing/runs').glob('K*_scale*seed*/data.csv'))
    print('Finished timing cases, mean corrected (40,60], raw, corrected [40,60]')
    for p in paths:
        assert (p.parent/'DONE').exists()
        with p.open() as f:rows=list(csv.DictReader(f))
        assert float(rows[-1]['tick'])==60
        a=np.array([[float(r[c]) for c in ('loops_per_cell','raw_mean')] for r in rows if float(r['tick'])>=40])
        assert len(a)==41
        print(p.parent.name,*np.round(a[1:].mean(axis=0),6),round(a[:,0].mean(),6))

def ladder():
    # Real symmetric scalar nearest-neighbor tridiagonal eigenproblem.
    print('N, cutoff, balanced ground energy, mean k, reward mean k, minimum absolute reward eigenvalue')
    for N in (128,1024,8192,65536,524288):
        for cutoff in (400,800):
            k=np.arange(cutoff+1)
            h=(39.6353/400)*(N+10*k[:-1]+5)
            diag=np.r_[h,0]+np.r_[0,h]
            def solve(sign):
                E,V=eigh_tridiagonal(diag+sign*4*.26893*k,-h,lapack_driver='stev')
                return E,k@(V[:,0]**2)
            e,b=solve(1)
            w,r=solve(-1)
            print(N,cutoff,*(round(x,7) for x in (e[0],b,r,min(abs(w)))),flush=True)
            assert e[0]>0

def local(w,report=True):
    V,E,graph,ports=quotient(w)
    count=Counter(E(i) for i in graph)
    b=np.full(len(w)//2,-2.)
    for i in graph:b[i[0]]+=1/count[E(i)]
    assert np.isclose(b.sum(),len(count)-len(w))
    if not report:return b
    print('cells, total, positive, negative, counts +/-, RMS local, naive radius-0 mean theta',len(b),
          *(round(x,7) for x in (b.sum(),b[b>1e-9].sum(),b[b< -1e-9].sum())),sum(b>1e-9),sum(b< -1e-9),
          round(np.mean(b*b)**.5,6),round(np.sqrt(np.maximum(0,-10.66*b)).mean(),6))

def exact_bends(w):
    E,graph=quotient(w)[1:3]
    count=Counter(E(i) for i in graph)
    b=[Fraction(-2) for _ in range(len(w)//2)]
    for i in graph:b[i[0]]+=Fraction(1,count[E(i)])
    assert sum(b)==len(count)-len(w)
    return b

def first_shell(w,out):
    states=[w]+[changed(w,z) for z in out if z[3]!=analyse(w)[1]]
    B=[exact_bends(u) for u in states]
    m=[max(x) for x in zip(*B)]
    start=len(w)//2-10
    seam=sorted([a if a<start else b for a,r,b,s,t in w if (a<start)!=(b<start)])
    print('First shell, states, original seam endpoints, always negative',len(B),seam,[i for i,x in enumerate(m) if x<0])
    for i in seam:print('at',i,'bends',Counter(str(b[i]) for b in B))
    print('exterior range',min(sum(b[:start]) for b in B),max(sum(b[:start]) for b in B))
    assert len(B)==19 and all(m[i]<0 for i in seam)

def small():
    f=flat(3)
    h=insert(f,f[0])
    for w in (f,h):
        print('small',analyse(w))
        out=audit(w)
        print('by loop count',Counter(sum(r[-1].values()) for r in out))
    assert out
    first_shell(h,out)
    _,w,_,_=example()
    s=audit(w)
    first_shell(w,s)
    print('Local bend, one pocket then openings A and B')
    for u in (w,changed(w,s[0]),changed(w,s[3])):local(u)
    # Test the summed constraint conditional on a Hermitian shape term in the
    # fixed-count 8-state truncation, no contents, size term suppressed.
    # Each bit flips a distinct pair. For a graph Laplacian at positive strength
    # and b total =4-4*count, solve the generalized zero condition analytically.
    print('Eight-state unsigned Laplacian crossing t/a = 2/3')
    X=np.array([[0.,1.],[1.,0.]])
    ops=[np.kron(np.kron(X if j==0 else np.eye(2),X if j==1 else np.eye(2)),X if j==2 else np.eye(2)) for j in range(3)]
    L=3*np.eye(8)-sum(ops)
    V=np.diag([sum(x)-1 for x in product((0,1),repeat=3)])
    alpha=4*.26893
    s=[z for z in s if sum(z[3].values())!=280]
    cube=[]
    for x in product((0,1),repeat=3):
        u=w
        for flag,j in zip(x,(3,9,14)):
            if flag:u=changed(u,s[j])
        cube.append(local(u,False))
    cube=np.asarray(cube)
    assert np.allclose(cube.sum(axis=1),-4*np.diag(V))
    neg=np.flatnonzero(cube.max(axis=0)<-1e-9)
    print('Always-negative cells',neg.tolist())
    if len(neg):print('Example',neg[0],cube[:,neg[0]])
    nonpos=np.flatnonzero(cube.max(axis=0)<1e-9)
    print('Cells never positive',len(nonpos),'sum over those per state',cube[:,nonpos].sum(axis=1))
    for ratio in [.5,2/3,.75,1.]:
        C=alpha*(ratio*L+V)
        E,U=np.linalg.eigh(C)
        print('t/a, ground, first excited, ground weight on 000',ratio,E[0],E[1],U[0,0]**2)
        assert abs(E[0]-alpha*(3*ratio+.5-3*np.sqrt(ratio**2+.25)))<1e-12
        if ratio==2/3:assert abs(E[0])<1e-12
if __name__=='__main__':
    timing()
    small()
    ladder()
    archived()
