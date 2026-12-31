import numpy as np,glob,os,time,scipy.sparse as sp
t0=time.time();H=os.path.expanduser('~/mnt/');rng=np.random.default_rng(2);R={}
b=sorted(glob.glob(H+'ordinary3_Opposite32k01/paths/block_*'))
for x in b[-1::-15][:5]:
    for j,n in enumerate(('LowA','LowB','HighA','HighB')):
        if time.time()-t0>155:break
        z=np.load(x+'/%d.npz'%j);J=z['p'][:,6:11].astype(np.int64);P=z['p'][:,1:6];T=z['v'][:,1]%40;t=T[P];N=len(J)
        lay=np.where(t.max(1)-t.min(1)>1,t.max(1),t.min(1));c=np.bincount(lay,minlength=40);ok=np.where(c[lay]>=.8*c.max())[0];g=rng.choice(ok,96,replace=False)
        A=sp.csr_matrix((np.ones(5*N,np.float32),(np.repeat(np.arange(N),5),J.ravel())),shape=(N,N));S=np.zeros((N,96),np.float32);S[g,np.arange(96)]=1;C=[np.ones(96)]
        while C[-1].mean()<.2*N:
            S=((A@S+S)>0).astype(np.float32);C.append(S.sum(0,dtype=np.float64))
        C=np.log(np.array(C));m=np.median(C,1);o=[]
        for q in(.01,.1):
            k=int(np.searchsorted(m,np.log(q*N)));w=(np.log(q*N)-m[k-1])/(m[k]-m[k-1]);y=C[k-1]*(1-w)+C[k]*w;o.append(y.std())
        R.setdefault(n,[]).append(o)
M={n:np.array(v) for n,v in R.items()}
for n,v in M.items():print('%-6s frames %d spread at 1%% %.3f at 10%% %.3f'%(n,len(v),*v.mean(0)),'| each 10%',np.round(v[:,1],3))
c=np.mean([M[n].mean(0) for n in('LowA','HighA','HighB')],0);print('LowB over calm mean',np.round(M['LowB'].mean(0)/c,2),'sec %.0f'%(time.time()-t0))
