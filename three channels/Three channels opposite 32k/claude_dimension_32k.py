# Diffusion dimension of saved 32k webs from the chance of return. One process, small memory.
import numpy as np,scipy.sparse as sp,glob,os,time
t0=time.time();B=sorted(glob.glob(os.path.expanduser('~/mnt/ordinary3_Opposite32k01/paths/block_*')))[:-1];T=1200;pts=set(np.unique(np.round(np.geomspace(4,T,22)).astype(int)).tolist())
use=B[-1:-42:-8];print('checkpoints',[b[-6:] for b in use]);R={}
for b in use:
    for j,n in enumerate(('LowA','LowB','HighA','HighB')):
        if time.time()-t0>140:break
        p=np.load(b+'/%d.npz'%j)['p'];N=len(p);J=p[:,6:11].astype(np.int64);assert J.max()<N and J.min()>=0
        A=sp.csr_matrix((np.full(5*N,.2),(np.repeat(np.arange(N),5),J.ravel())),shape=(N,N));assert abs(A-A.T).max()<1e-9
        z=np.random.default_rng(3).choice([-1.,1.],size=(N,4));q=[]
        for t in range(1,T+1):
            z=A@z
            if t in pts:q.append((2*t,(z**2).sum()/N/4))
        q=np.array(q);s=np.sqrt(q[1:,0]*q[:-1,0]);d=-2*np.diff(np.log(q[:,1]))/np.diff(np.log(q[:,0]));R.setdefault(n,[]).append(d)
print('steps ',' '.join('%6d'%x for x in s[::2]))
for n,v in R.items():
    v=np.array(v);print('%-6s'%n,' '.join('%6.2f'%x for x in v.mean(0)[::2]),'| peak %.2f (each %s)'%(v.mean(0).max(),' '.join('%.2f'%x for x in v.max(1))))
print('sec %.0f'%(time.time()-t0))
