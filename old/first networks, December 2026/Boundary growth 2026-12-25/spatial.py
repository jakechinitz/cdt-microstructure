"""Exact boundary flags of a generic 4D zonotope. Caches neither full graph nor adjacency on disk."""
import numpy as np,csv,sys
from itertools import combinations,permutations
from collections import Counter
from numba import njit
from zones import dirs
from math import pi
from pathlib import Path
from time import perf_counter
@njit
def distances(G,sources,flag):
    n=len(G);queue=np.empty(n,np.int32);d=np.empty(n,np.int32);means=[]
    for s in sources:
        d[:]=-1;d[s]=0
        queue[0]=s;a=0;b=1
        while a<b:
            x=queue[a];a+=1
            for y in G[x]:
                if d[y]<0:
                    queue[b]=y;b+=1;d[y]=d[x]+1
                elif flag:assert (d[y]-d[x])%2==1
        assert a==n
        means.append(d.sum()/(n-1))
    return np.mean(np.array(means))
perms=list(permutations(range(3)))
@njit
def fill(ridges,tri,perm,swap):
    f=len(tri)
    G=np.empty((f*48,4),np.int32)
    for i in range(f):
        for j in range(6):
            a,b,c=perm[j]
            for mask in range(8):
                idx=i*48+j*8+mask
                G[idx,0]=i*48+j*8+(mask^(1<<a))
                G[idx,1]=i*48+swap[j,0]*8+mask
                G[idx,2]=i*48+swap[j,1]*8+mask
                other,face=ridges[i,c*2+((mask>>c)&1)]
                e=face//2
                oa=-1;ob=-1
                for l in range(3):
                    if tri[other,l]==tri[i,a]:oa=l
                    if tri[other,l]==tri[i,b]:ob=l
                assert oa>=0 and ob>=0
                tag=((face%2)<<e)|(((mask>>a)&1)<<oa)|(((mask>>b)&1)<<ob)
                for h in range(6):
                    if perm[h,0]==oa and perm[h,1]==ob:
                        G[idx,3]=other*48+h*8+tag
    for i in range(len(G)):
        for j in range(4):
            assert G[G[i,j],j]==i and G[i,j]!=i
            for l in range(j):assert G[i,j]!=G[i,l]
    return G
def build(m,seed,flags=True):
    rng=np.random.default_rng(5407+seed)
    u=dirs(m,seed)
    tri=np.array(list(combinations(range(m),3)))
    vec=u[tri]
    normal=np.column_stack([(-1)**i*np.linalg.det(np.delete(vec,i,axis=2)) for i in range(4)])
    lens=np.linalg.norm(normal,axis=1);V=2*lens.sum()
    dirs0=normal/lens[:,None]
    sg=np.where(dirs0@u.T>0,1,0)
    sg[np.arange(len(sg))[:,None],tri]=0
    ones=(1<<m)-1
    bit=[1<<i for i in range(m)]
    tri=np.tile(tri,(2,1))
    ast=[tuple(map(int,t)) for t in tri]
    masks=[sum(bit[i] for i in np.flatnonzero(row)) for row in sg]
    masks+=[ones^mask^bit[i]^bit[j]^bit[k] for mask,(i,j,k) in zip(masks,ast[:len(sg)])]
    f=len(tri)
    R=np.empty((f,6,2),np.int32)
    Vtx=Counter();ed={};waiting={}
    gram=u@u.T
    for l,((i,j,k),z) in enumerate(zip(ast,masks)):
        a,b,c=bit[i],bit[j],bit[k]
        Vtx.update((z,z+a,z+b,z+c,z+a+b,z+a+c,z+b+c,z+a+b+c))
        for axis,(x,y,w) in enumerate(((i,j,k),(j,i,k),(k,i,j))):
            for side,base in enumerate((z,z+bit[x])):
                key=(y,w,base)
                if key in waiting:
                    other,h=waiting.pop(key)
                    R[l,2*axis+side]=other,h;R[other,h]=l,2*axis+side
                else:waiting[key]=(l,2*axis+side)
            xy=gram[x,y];xw=gram[x,w]
            angle=np.arccos(np.clip((gram[y,w]-xy*xw)/np.sqrt((1-xy**2)*(1-xw**2)),-1,1))
            for mask,theta in [(z,angle),(z+bit[y],pi-angle),(z+bit[w],pi-angle),(z+bit[y]+bit[w],angle)]:
                key=(x,mask)
                weight,count=ed.get(key,(2*pi,0))
                ed[key]=(weight-theta,count+1)
    assert not waiting
    assert len(Vtx)-len(ed)+3*f-f==0
    deficits=np.array(list(ed.values()))
    bend=deficits[:,0].sum()
    assert abs(bend-4*pi*m)<1e-6 and deficits[:,0].min()>-1e-8
    assert np.all(np.diff(np.sort(R[:,:,0],axis=1),axis=1)>0)
    busiest=max(6*max(Vtx.values()),4*max(deficits[:,1]),16,48)
    # Each flag contains one face of each rank. At an edge there are 2 endpoint choices x 2 ridges per incident facet.
    # At a ridge there are 4 sides x 2 endpoints x 2 facets. At a facet centre there are 48 flags.
    facetD=distances(R[:,:,0].copy(),rng.integers(f,size=80),False)
    flagD=np.nan
    if flags:
        swaps=np.array([[perms.index((b,a,c)),perms.index((a,c,b))] for a,b,c in perms])
        G=fill(R,tri,np.array(perms),swaps)
        flagD=distances(G,rng.integers(len(G),size=32),True)
    probes=rng.normal(size=(6000,4));probes/=np.linalg.norm(probes,axis=1)[:,None]
    support=.5*np.abs(probes@u.T).sum(1)
    ideal=(V/(2*pi**2))**(1/3)
    return [seed,m,f,48*f,len(Vtx),len(ed),busiest,facetD,flagD,V,bend,bend/(3*(2*pi*pi)**(2/3)*V**(1/3)),support.std()/support.mean(),np.sqrt(np.mean((support/ideal-1)**2)),deficits[:,0].max(),max(Vtx.values())]
if __name__=='__main__':
    with open(sys.argv[1],'x',newline='') as fout:
        w=csv.writer(fout);w.writerow('seed m facets tetra vertices edges busiest facet_distance tetra_distance volume bend bend_over_round support_cv support_rms max_deficit peak_cubes'.split())
        for m in (6,8,12,18,26,36,50):
            for seed in range(5):
                ts=perf_counter()
                row=build(m,seed,m<=36);w.writerow(row);fout.flush()
                print(m,seed,np.round(row[6:9],2),np.round(row[11:14],3),round(perf_counter()-ts,1),flush=True)
