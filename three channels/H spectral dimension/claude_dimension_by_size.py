import gzip,re,os,glob,time,gc,numpy as np,scipy.sparse as sp
H=os.path.expanduser('~/mnt/');t0=time.time();T=1200;pts=set(np.unique(np.round(np.geomspace(4,T,22)).astype(int)).tolist())
def nb_json(f):
    b=gzip.open(f,'rb').read();j=b.rindex(b'"nbr"');b=b[j+6:];b=b[:b.index(b'}')].translate(bytes(x if 48<=x<=57 else 32 for x in range(256)))
    a=np.array(b.split(),dtype=np.int64).reshape(-1,6);ids=np.sort(a[:,0]);J=np.empty((len(a),5),np.int64);J[np.searchsorted(ids,a[:,0])]=np.searchsorted(ids,a[:,1:]);return J
def curve(J):
    N=len(J);A=sp.csr_matrix((np.full(5*N,.2),(np.repeat(np.arange(N),5),J.ravel())),shape=(N,N));assert abs(A-A.T).max()<1e-9
    z=np.random.default_rng(3).choice([-1.,1.],size=(N,4));q=[]
    for t in range(1,T+1):
        z=A@z
        if t in pts:q.append((2*t,(z**2).sum()/N/4))
    q=np.array(q);return -2*np.diff(np.log(q[:,1]))/np.diff(np.log(q[:,0])),N
P={}
def add(n,fs,load):
    C=[];
    for f in fs:
        if time.time()-t0>160:break
        d,N=curve(load(f));C.append(d);gc.collect()
    C=np.array(C);P[n]=(N,C.mean(0).max());print(n,'pieces',N,'peak of mean %.2f'%P[n][1],'each',np.round(C.max(1),2),'sec %.0f'%(time.time()-t0),flush=True)
b=sorted(glob.glob(H+'ordinary3_Fresh16k01/measurement/block_*'))
for j in(0,1):add('16k web%d'%(j+1),[x+'/%d.npz'%j for x in b[-1::-45][:4]],lambda f:np.load(f)['p'][:,6:11].astype(np.int64))
for r in('M64','R64'):
    s=sorted(glob.glob(H+'large_volume_2026-12-08/runs/'+r+'/snapshots/*.gz'),key=lambda n:int(re.findall(r'\d+',os.path.basename(n))[0]));add('64k '+r,s[-1::-7][:3],nb_json)
g=[(P['16k web1'][0],(P['16k web1'][1]+P['16k web2'][1])/2),(72400,3.055),(P['64k M64'][0],(P['64k M64'][1]+P['64k R64'][1])/2),(588000,3.523)]
x=np.array([n**-.25 for n,_ in g]);y=np.array([v for _,v in g]);c=np.polyfit(x,y,1);print('fit: at infinite size %.2f'%c[1],'misses',np.round(y-np.polyval(c,x),3),'points',np.round(y,2))
