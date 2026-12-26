"""Measure the same shape indicators under only a change in the conserved resolution."""
from fifth_space import measure,here,where,root,g,quick,gzip,np,struct,csv
from fifth_reduce import earlier
p=np.load(here/'backward_weights.npz')
d=np.load(where/'energy/active/base.npz')
r=np.loadtxt(here/'native_edges.csv',skiprows=1,delimiter=',',dtype=int)
start=r[(r[:,0]==1)&(r[:,1]==0),2][0]
keys=np.unique(r[(r[:,0]==1)&(r[:,1]==start),2])
reps=np.load(here/'native_40.npz')['W']
m30=measure(d['K'][keys-20])
m40=measure(np.array([quick(x.astype(np.int64))[0] for x in reps]))
ms=[]
for j in range(32):
    with gzip.open(root/('%02d.gz'%j),'rb') as f:buf=f.read()
    keys=dict.fromkeys(key for _,_,_,key in struct.iter_unpack('<HHH400s',buf))
    A=np.frombuffer(b''.join(keys),dtype='<i2').reshape(-1,200)
    assert len(A)==len(np.load(root/('links%02d.npz'%j))['a'])
    ms.append(measure(A))
    if j%8==7:print(j,flush=True)
m50=np.vstack(ms)
np.savez_compressed(here/'shape_indicators.npz',m30=m30,m40=m40,m50=m50)
with open(here/'backward_space.csv','w',newline='') as f:
    wr=csv.writer(f);wr.writerow('N avg_peak peak_half neck detached20'.split())
    for n,x in [(30,m30),(40,m40),(50,m50)]:
        q=p['p%d'%n]
        row=[n,q@x[:,0],q@(x[:,0]>=n/2),q@(x[:,1]>0),q@(x[:,1]>=20)]
        wr.writerow(row);print(*row)
