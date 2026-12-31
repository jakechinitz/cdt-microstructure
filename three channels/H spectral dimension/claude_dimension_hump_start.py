import sys
exec(open(sys.argv[1]).read().split("P={}")[0])
def js(b,k):
    j=b.index(b'"'+k+b'"');b=b[j+len(k)+2:];b=b[:b.index(b'}')].translate(bytes(x if 48<=x<=57 else 32 for x in range(256)));return np.array(b.split(),dtype=np.int64)
def run(J,lay,K):
    N=len(J);n=np.bincount(lay,minlength=K);S=n[lay]>=.35*n.max();A=sp.csr_matrix((np.full(5*N,.2),(np.repeat(np.arange(N),5),J.ravel())),shape=(N,N))
    z=np.random.default_rng(3).choice([-1.,1.],size=(N,4))*S[:,None];q=[]
    for t in range(1,T+1):
        z=A@z
        if t in pts:q.append((2*t,(z**2).sum()/S.sum()/4))
    q=np.array(q);d=-2*np.diff(np.log(q[:,1]))/np.diff(np.log(q[:,0]));s=np.sqrt(q[1:,0]*q[:-1,0]);return N,d.max(),s[d.argmax()],S.mean()
def low(t,K): # layer of a piece: the lower of its two layers
    a=t.min(1);b=t.max(1);return np.where(b-a>1,b,a)
G={}
def show(n,L):
    L=np.array(L);G[n]=L;print(n,'pieces %d peak %.2f each %s at %.0f steps, hump share %.2f'%(L[0,0],L[:,1].mean(),np.round(L[:,1],2),L[0,2],L[0,3]),'sec %.0f'%(time.time()-t0),flush=True)
for n,d,js_ in(('16k','ordinary3_Fresh16k01/measurement',(0,1)),('32k','ordinary3_Grown32k01/measurement',(0,1)),('32k paths','ordinary3_Opposite32k01/paths',(0,1,2,3))):
    b=sorted(glob.glob(H+d+'/block_*'))[-1];L=[]
    for j in js_:
        z=np.load(b+'/%d.npz'%j);t=(z['v'][:,1]%40)[z['p'][:,1:6]];L.append(run(z['p'][:,6:11].astype(np.int64),low(t,40),40))
    show(n,L)
L=[]
for r in('M64','R64'):
    f=max(glob.glob(H+'large_volume_2026-12-08/runs/'+r+'/snapshots/*.gz'),key=lambda n:int(re.findall(r'\d+',os.path.basename(n))[0]));b=gzip.open(f,'rb').read()
    v=js(b,b'vtime').reshape(-1,2);v=v[v[:,0].argsort()];p=js(b,b'pent').reshape(-1,6);p=p[p[:,0].argsort()];a=js(b,b'nbr').reshape(-1,6);a=a[a[:,0].argsort()];assert (a[:,0]==p[:,0]).all()
    del b;J=np.searchsorted(a[:,0],a[:,1:]);t=v[np.searchsorted(v[:,0],p[:,1:]),1]%80;L.append(run(J,low(t,80),80))
show('64k',L)
