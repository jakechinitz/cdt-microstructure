import gzip,re,os,glob,time,gc,sys,numpy as np,scipy.sparse as sp
from scipy.sparse.csgraph import shortest_path
H=os.path.expanduser('~/mnt/');t0=time.time();rng=np.random.default_rng(1)
def js(b,k):
    j=b.index(b'"'+k+b'"');b=b[j+len(k)+2:];b=b[:b.index(b'}')].translate(bytes(x if 48<=x<=57 else 32 for x in range(256)));return np.array(b.split(),dtype=np.int64)
def npz(f):
    z=np.load(f);return z['p'][:,1:6].astype(np.int64),z['p'][:,6:11].astype(np.int64),z['v'][:,1]%40,40
def old(run):
    f=max(glob.glob(H+'large_volume_2026-12-08/runs/'+run+'/snapshots/*.gz'),key=lambda n:int(re.findall(r'\d+',os.path.basename(n))[0]));b=gzip.open(f,'rb').read()
    v=js(b,b'vtime').reshape(-1,2);v=v[v[:,0].argsort()];p=js(b,b'pent').reshape(-1,6);p=p[p[:,0].argsort()];a=js(b,b'nbr').reshape(-1,6);a=a[a[:,0].argsort()]
    return np.searchsorted(v[:,0],p[:,1:]),np.searchsorted(a[:,0],a[:,1:]),v[:,1]%80,80
def rad(d,q):
    d=np.sort(d[(d>0)&np.isfinite(d)]);return d[int(q*len(d))]+0.
def smooth(d,q): # interpolated percentile of whole-number distances
    d=d[(d>0)&np.isfinite(d)].astype(int);c=np.cumsum(np.bincount(d))/len(d);k=int(np.searchsorted(c,q));return k-.5+(q-c[k-1])/(c[k]-c[k-1])
def go(name,W,no):
    P,J,T,K=W;N=len(P);t=T[P];O=np.bincount(P.ravel(),minlength=len(T));big=np.array([O[T==s].max() for s in range(K)])
    A=sp.csr_matrix((np.ones(5*N,np.int8),(np.repeat(np.arange(N),5),J.ravel())),shape=(N,N))
    # owners of space cells looking forward: four points in layer s, one in s+1
    L=[];S=np.zeros((N,4),np.int64)
    base=np.full(N,-1)
    for k in range(5):
        idx=[a for a in range(5) if a!=k];m=(t[:,idx]==t[:,idx[:1]]).all(1)&(t[:,k]==(t[:,idx[0]]+1)%K);base[m]=t[m][:,idx[0]];S[m]=np.sort(P[m][:,idx],1)
    n=np.bincount(base[base>=0],minlength=K);act=n>=.35*n.max();r=np.full((K,4),np.nan)
    for s in np.where(act)[0]:
        c=np.where(base==s)[0];cell=S[c];F=np.concatenate([np.delete(cell,k,1) for k in range(4)]);own=np.tile(np.arange(len(c)),4)
        key=(F[:,0]*len(T)+F[:,1])*len(T)+F[:,2];o=np.argsort(key,kind='stable');a,b=own[o][::2],own[o][1::2];assert (key[o][::2]==key[o][1::2]).all()
        B=sp.csr_matrix((np.ones(2*len(a)),(np.r_[a,b],np.r_[b,a])),shape=(len(c),len(c)))
        g=rng.choice(len(c),min(no,len(c)),replace=False);d1=shortest_path(B,unweighted=True,indices=g).ravel();d2=shortest_path(A,unweighted=True,indices=c[g])[:,c].ravel()
        f=n[s]**(1/3);r[s]=[smooth(d1,.1)/f,smooth(d1,.9)/f,smooth(d2,.1)/f,smooth(d2,.9)/f]
    m=act&np.roll(act,1)&np.roll(act,-1);sg=(-1.)**np.arange(K);D=lambda y:y-.5*(np.roll(y,1)+np.roll(y,-1));par=np.sign((sg*D(np.log(big)))[m].mean())
    q=[100*(par*sg*D(np.log(r[:,k])))[m].mean() for k in range(4)];print('%-14s layers %2d alternation %.2f | in layer 10%% %+5.1f 90%% %+5.1f | through spacetime 10%% %+5.1f 90%% %+5.1f | far radius %.0f in layer, %.0f through'%(name,m.sum(),abs((sg*D(np.log(big)))[m].mean()),*q,np.nanmean(r[:,1]*n**(1/3)),np.nanmean(r[:,3]*n**(1/3))),'sec %.0f'%(time.time()-t0),flush=True);gc.collect()
o=sorted(glob.glob(H+'ordinary3_Opposite32k01/paths/block_*'));w=H+'ordinary3_Grown32k01/measurement/block_00160000/1.npz'
for name,f,k in(('LowB 200k',lambda:npz(o[-1]+'/1.npz'),40),('LowB 180k',lambda:npz(o[-21]+'/1.npz'),40),('LowA 200k',lambda:npz(o[-1]+'/0.npz'),40),('32k web2 160k',lambda:npz(w),40),('C15 64k',lambda:old('C15'),24),('R64 64k',lambda:old('R64'),24)):
    if time.time()-t0>140:print('stopped before',name);break
    go(name,f(),k)
