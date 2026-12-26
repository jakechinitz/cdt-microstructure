import numpy as np
for f in ('sc','sa','sb'):
    d=np.array([[float(x) for x in l.split()] for l in open(f) if len(l.split())==7]);print(f,'lines %d S %d'%(d[0,0],d[0,1]),'top of A',d[:,3].tolist(),'at limit',d[:,6].tolist())
    V=(d[1:,2]+d[:-1,2])/2;s=np.diff(d[:,3])/np.diff(d[:,2]);print('   V',V.tolist(),'\n   slope',np.round(s,3).tolist(),'\n   (2-slope)V^(2/3)',np.round((2-s)*V**(2/3),2).tolist())
