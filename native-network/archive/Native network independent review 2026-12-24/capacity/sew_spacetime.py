"""Build a flat incoming collar, one closed cap, and a static outgoing
pocket collar. Work in squared lengths, unit cage edge, angles in turns.
Independent four-simplex assembly and first variations. python -B sew_spacetime.py
"""
from point_cap import X, data, tet, evaluate, D, old6, least_squares
from size_kernel import flat,insert,quotient,F
from geometry import pocket
from cap import scale
from itertools import combinations
from math import pi
from collections import Counter
import numpy as np
assert __debug__
starts=[([0.,0.],.5),(X[2,1:],.5),([1.,1.],.1)]
def saddle(p,h):
    z=np.r_[p,np.log(h)]
    opt=least_squares(lambda r:data(r)[0],z,bounds=([-5,-5,-6],[5,5,3]),
                      gtol=1.e-13,ftol=1.e-13,xtol=1.e-13,max_nfev=250)
    s=np.repeat(data(opt.x)[1][[0,2,3]],[20,20,10])
    val,g,m=evaluate(s)
    assert max(abs(g))<1.e-9
    return s,val,m+m.T
def caps():
    return [saddle(*z) for z in starts]
def make_complex(height):
    f=flat(3)
    w=insert(f,f[0])
    v=quotient(w)[0]
    pv=quotient(pocket())[0]
    points=sorted({pv((c,i)) for c in range(10) for i in range(10)})
    vid={v((c+54,i)):j for j,(c,i) in enumerate(points)}
    assert len(vid)==20
    for c in range(10):
        for i in range(10):
            assert vid[v((c+54,i))]==points.index(pv((c,i)))
    for c in range(54):
        for i in range(10):
            a=v((c,i))
            if a not in vid:vid[a]=100+len(vid)
    assert len(vid)==68
    middle=lambda c,i:vid[v((c,i))]
    cells=[]; lengths={}
    def add(row,L):
        assert len(set(row))==5
        cells.append(row)
        for i,j in combinations(range(5),2):
            key=tuple(sorted((row[i],row[j])))
            assert abs(lengths.setdefault(key,L[i,j])-L[i,j])<1e-12
    # Pre-slice face 0 and two post-slice banks have the same centroid at
    # birth. Their disjoint post-slice centroids separate on the outer slice.
    for post,web in enumerate([f,w]):
        for k,(a,r,b,s,G) in enumerate(web):
            face=(20 if k==0 else 200+k) if not post else (
                201+k if k<107 else 21+(k-107) if k<126 else 20)
            if face==20:
                assert {middle(a,x) for x in F[r]}==set(old6)
            for c,q in [(a,r),(b,s)]:
                for i,x in enumerate(F[q]):
                    u,z=sorted([x,F[q][i-1]])
                    row=[middle(c,u),middle(c,z),face,400+c if c<54 else 40+(c-54)]
                    # Point order then face then cell. Consistent on shared facets.
                    order=sorted(range(2),key=row.__getitem__)+[2,3]
                    out=[j+1000*(post+1) for j in row]
                    if post and face==20:out[2]=2900+k
                    bot,top=(row,out) if post else (out,row)
                    for split in range(4):
                        ix=order[:split+1]+order[split:]
                        slab=[0]*(split+1)+[1]*(4-split)
                        vertices=[(bot,top)[k][t] for k,t in zip(slab,ix)]
                        Y=np.c_[X[ix],height*np.array(slab)]
                        add(vertices,np.sum((Y[:,None,:]-Y[None,:,:])**2,axis=2))
    for i,j in combinations(range(50),2):
        if D[i,j]>0:assert abs(lengths[(i,j)]-D[i,j])<1.e-11
    for t in tet:cells.append([*map(int,t),50])
    for i in range(50):lengths[i,50]=1.
    assert len(set(tuple(sorted(c)) for c in cells))==len(cells)
    facets=Counter(tuple(sorted(c[j] for j in ids)) for c in cells for ids in combinations(range(5),4))
    assert all(m==1+(min(f)<1000) for f,m in facets.items())
    assert sum(m==1 for m in facets.values())==24*(54+64)
    return np.array(cells),lengths

class Assembly:
    def __init__(self,height=1.):
        c,L=make_complex(height)
        self.c=c
        self.keys=list(L)
        self.ids={r:i for i,r in enumerate(self.keys)}
        self.sq=np.array(list(L.values()))
        self.rad=[self.ids[j,50] for j in range(50)]
        self.at=np.array([[self.ids[tuple(sorted([row[i],row[j]]))] for i,j in combinations(range(5),2)] for row in c])
        tc=np.array([sorted(set(range(5))-{i,j}) for i,j in combinations(range(5),2)])
        self.tri,inv=np.unique(np.sort(c[:,tc].reshape(-1,3)),axis=0,return_inverse=True)
        self.inv=inv.ravel()
        self.tf=np.array([[self.ids[(u,v)] for u,v in combinations(row,2)] for row in self.tri])
        self.total=np.where(self.tri[:,0]>=1000,.5,1.)
        self.inner=np.array([min(k)<1000 for k in self.keys])
        self.interface=np.array([max(k)<1000 and 50 not in k for k in self.keys])
        self.bottomcap=np.array([max(k)<50 for k in self.keys])
    def calc(self,l):
        a,b=np.triu_indices(5,1)
        d=np.zeros((len(self.c),5,5))
        d[:,a,b]=d[:,b,a]=l[self.at]
        G=(d[:,:4,4,None]+d[:,None,4,:4]-d[:,:4,:4])/2
        np.linalg.cholesky(G)
        A=np.vstack([np.eye(4),-np.ones(4)])
        n=A@np.linalg.inv(G)@A.T
        norm=np.sqrt(np.diagonal(n,axis1=1,axis2=2))
        angle=np.arccos(-n[:,a,b]/(norm[:,a]*norm[:,b]))
        turn=self.total-np.bincount(self.inv,weights=angle.ravel()/(2*pi))
        f,p,q=l[self.tf].T
        ar=np.sqrt(4*p*f-(p+f-q)**2)/4
        der=np.stack([p+q-f,q+f-p,p+f-q],axis=1)*(turn/(16*ar))[:,None]
        grad=np.bincount(self.tf.ravel(),weights=der.ravel())
        return turn@ar,grad,turn

def spatial_masks(a):
    seam=set(old6)
    ring=np.array([i<20 and j<20 and i in seam and j in seam for i,j in a.keys])
    new=np.array([j<20 for i,j in a.keys])&~ring
    # Every cap edge between two old corners should be on the rim.
    assert ring.sum()==6 and new.sum()==24
    return ring,new
def check(H=1.):
    a=Assembly(H)
    ring,new=spatial_masks(a)
    print('collar H, 4-simplices, triangles, edges, varied interior, birth slice, cap boundary',H,len(a.c),len(a.tri),len(a.keys),a.inner.sum(),a.interface.sum(),a.bottomcap.sum())
    for tag,(s,val,m) in zip('ABC',caps()):
        sq=a.sq.copy();sq[a.rad]=s
        full,g,turn=a.calc(sq)
        print(tag,'bare, full, predicted',val,full,val-np.sqrt(6)+4*H)
        assert abs(full-(val-np.sqrt(6)+4*H))<1.e-8
        assert abs(g[a.rad]).max()<1.e-10
        print('rim gradient',np.round(g[ring],7),'other 24 cage edges',min(g[new]),max(g[new]))
        print('nonzero interface equations, interior equations',sum(abs(g[a.interface])>1.e-9),sum(abs(g[a.inner])>1.e-9))
        print('all 290 cap edges gradient norm, all interior gradient norm',np.linalg.norm(g[a.bottomcap]),np.linalg.norm(g[a.inner]))
        # Each original cage-edge triangle at the seam has area 1/sqrt(6).
        vec=np.zeros(len(g))
        t=1/np.sqrt(6)
        for j,(r,l) in enumerate(a.keys):
            if l>=50:continue
            vec[j]=m[r,l]
            if new[j]:vec[j]+=H/12
            elif ring[j]:vec[j]-=H/6+(2*D[old6[0],20]-1)/(16*t)
            elif r in old6 and l==20:vec[j]-=2/(16*t)
        assert abs(g[a.interface]-vec[a.interface]).max()<1.e-9
        # Verify gradients by varying actual shared squared lengths.
        for mask in [new,ring]:
            k=np.flatnonzero(mask)[0]
            plus=sq.copy();minus=sq.copy()
            plus[k]+=1.e-5;minus[k]-=1.e-5
            fd=(a.calc(plus)[0]-a.calc(minus)[0])/2.e-5
            print('finite difference vs analytic',a.keys[k],fd,g[k])
            assert abs(fd-g[k])<1.e-6

if __name__=='__main__':check()
