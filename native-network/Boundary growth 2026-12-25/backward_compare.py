from backward_measure import measure,where,here
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
d=np.load(where/'energy/active/base.npz')
n=d['N'];ii=n==30
z=np.load(here/'backward_swap_state.npz')
q=z['q'][ii];p=q**2
m=measure(d['K'],d['X'][ii])
assert len(q)==len(m)
i,j,_,_=d['sw'].T.astype(int)
s=csr_matrix((np.ones(len(i)),(i,j)),shape=(len(n),len(n)))
r=np.loadtxt(here/'native_edges.csv',skiprows=1,delimiter=',',dtype=int)
seeds=np.unique(r[(r[:,0]==1)&(r[:,2]>=20),2])
dist=dijkstra(s,directed=False,indices=seeds,unweighted=True,min_only=True)[ii]
raw=1/d['aut'][ii];raw/=sum(raw)
print('class TV from micro',abs(p-raw).sum()/2)
for name,w in [('harmonic',p),('micro',raw)]:
    print(name,'peak',w@m[:,0],'half',w@(m[:,0]>=15),'neck',w@(m[:,1]>0),'mean swap distance',w@dist,'distance fractions',np.bincount(dist.astype(int),weights=w))
np.savez_compressed(here/'backward_swap_shape.npz',metrics=m,distance=dist)
