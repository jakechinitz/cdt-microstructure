import os,re,gzip,sys,time,json,gc,numpy as np
from scipy.sparse import csr_matrix,coo_matrix
from scipy.sparse.csgraph import shortest_path
H=os.path.expanduser('~/mnt/');L=H+'large_volume_2026-12-08/runs/';rng=np.random.default_rng(1)
def load(p):
    s=gzip.open(p,'rb').read();a=s.index(b'"vtime"');i=s.index(b'"pent"');j=s.index(b'"nbr"')
    v=np.fromstring(re.sub(rb'[^0-9]+',b' ',s[a+8:i]),dtype=np.int64,sep=' ').reshape(-1,2);b=np.fromstring(re.sub(rb'[^0-9]+',b' ',s[i+6:j]),dtype=np.int64,sep=' ').reshape(-1,6)[:,1:]
    o=np.argsort(v[:,0]);return v[o,0],v[o,1],np.searchsorted(v[o,0],b)
def read(p):
    key,t,q=load(p);T=t[q];deg=np.bincount(q.ravel(),minlength=len(t));K=80;top=np.zeros(K,np.int64);O=np.zeros(K);n=np.zeros(K);d=np.full(K,np.nan);allt=[]
    for k in range(K):
        w=np.where(t==k)[0];r=w[np.argsort(-deg[w])];top[k]=key[r[0]];O[k]=deg[r[0]];allt.append(set(key[r[:3]].tolist()))
    M=[]
    for col in range(5):
        r=np.delete(np.arange(5),col);ok=(T[:,r]==T[:,r[:1]]).all(1)&(T[:,col]!=T[:,r[0]]);M.append(np.sort(q[ok][:,r],1))
    M=np.unique(np.concatenate(M),axis=0);tt=t[M[:,0]];n=np.bincount(tt,minlength=K).astype(float)
    for k in np.where(n>n.max()*.35)[0]:
        c=M[tt==k];F=np.concatenate([np.delete(c,i,1) for i in range(4)]);o=np.tile(np.arange(len(c)),4);s=np.lexsort(F.T[::-1]);F=F[s];o=o[s];e=(F[1:]==F[:-1]).all(1);x=o[:-1][e];y=o[1:][e];m=len(c)
        A=csr_matrix((np.ones(2*len(x),np.int8),(np.r_[x,y],np.r_[y,x])),shape=(m,m));d[k]=shortest_path(A,unweighted=True,indices=rng.integers(0,m,40)).mean()/m**(1/3)
    return top,O,n,d,allt
def names(r):return sorted(os.listdir(L+r+'/snapshots'),key=lambda n:int(re.findall(r'\d+',n)[0]))
T0=time.time();run=sys.argv[1];want=[int(x) for x in sys.argv[2].split(',')];s0=int(open(L+run+'/start_sweep.txt').read().split()[0]);N={(int(re.findall(r'\d+',x)[0])-s0)//1000:x for x in names(run)};ks=sorted(N);par=None;first=None;A=[]
for w in want:
    k=min(ks,key=lambda x:abs(x-w))
    if time.time()-T0>150:print('time');break
    top,O,n,d,al=read(L+run+'/snapshots/'+N[k]);ok=np.where(np.isfinite(d))[0]
    if par is None and w==want[0]:
        z=np.log(O);c=np.mean([(1 if j%2==0 else -1)*(z[j]-(z[j-1]+z[(j+1)%80])/2) for j in ok]);par=0 if c>0 else 1;first=(top,al,ok)
    f=lambda v:np.mean([(1 if j%2==par else -1)*(v[j]-(v[j-1]+v[(j+1)%80])/2) for j in ok if np.isfinite(v[j-1]) and np.isfinite(v[(j+1)%80])])
    hi=[j for j in first[2] if j%2==par];lo=[j for j in first[2] if j%2!=par]
    print('%s %4dk distance contrast %+.1f%% | busiest contrast %+.2f | same busiest point as first: high layers %.0f%%, low layers %.0f%% | still in top 3: %.0f%%, %.0f%%'%(run,k,100*f(np.log(np.where(np.isfinite(d),d,np.nan))),f(np.log(O)),100*np.mean([top[j]==first[0][j] for j in hi]),100*np.mean([top[j]==first[0][j] for j in lo]),100*np.mean([first[0][j] in al[j] for j in hi]),100*np.mean([first[0][j] in al[j] for j in lo])),flush=True);A.append(f(np.log(np.where(np.isfinite(d),d,np.nan))));gc.collect()
print(run,'mean %.1f%% scatter %.1f%%  %.0fs'%(100*np.mean(A),100*np.std(A,ddof=1),time.time()-T0))
