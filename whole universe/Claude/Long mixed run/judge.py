# Agreement of chains. Rank-normalised split and folded R-hat, and independent looks per chain. usage: judge.py dir drop_fraction names...
import sys,glob,numpy as np
from statistics import NormalDist
d,drop,names=sys.argv[1],float(sys.argv[2]),sys.argv[3:]
def load(n,ext):
    r=[]
    for f in sorted(glob.glob(f'{d}/{n}_0*.{ext}')):r+= [list(map(float,l.split(','))) for l in open(f) if l.strip()]
    return np.array(r)
def act(x):
    x=x-x.mean();n=len(x);m=1<<int(np.ceil(np.log2(2*n)));f=np.fft.rfft(x,m);c=np.fft.irfft(f*np.conj(f),m)[:n]/n;c/=c[0];t=1.
    for k in range(1,n//2-1,2):          # Geyer: add neighbouring pairs while positive
        p=c[k]+c[k+1]
        if p<0:break
        t+=2*p
    return max(t,1.)
nd=NormalDist()
def rhat(X):
    m=min(map(len,X))//2*2;H=np.array([h for x in X for h in(x[-m:][:m//2],x[-m:][m//2:])])
    def one(H):
        r=H.ravel().argsort(kind='stable').argsort(kind='stable')+1.;u,inv=np.unique(H.ravel(),return_inverse=True)
        r=(np.bincount(inv,r)/np.bincount(inv))[inv];z=np.array([nd.inv_cdf((q-.375)/(H.size+.25)) for q in r]).reshape(H.shape);n=z.shape[1]
        W=z.var(1,ddof=1).mean();B=z.mean(1).var(ddof=1);return ((n-1)/n+B/W)**.5
    return max(one(H),one(abs(H-np.median(H))))
V=[load(n,'vol') for n in names];C=[load(n,'csv') for n in names]
print('sweeps',[int(v[-1,0]) for v in V],'dropping first %.0f%%'%(100*drop))
cut=lambda a:a[int(drop*len(a)):]
for lab,S,c,st in[('hump size A',V,3,10),('distance',C,8,100),('busiest share',C,5,100),('unsliced share',C,9,100),('points',V,2,10)]:
    X=[cut(a)[:,c] for a in S];t=[act(x) for x in X]
    print('%-15s'%lab,'means',' '.join('%7.3f'%x.mean() for x in X),'| error',' '.join('%.3f'%(x.std()*(q/len(x))**.5) for x,q in zip(X,t)),'| looks',' '.join('%4.0f'%(len(x)/q) for x,q in zip(X,t)),'| settling',' '.join('%5.0f'%(q*st) for q in t),'| Rhat %.3f'%rhat([x[::max(1,100//st)] for x in X]))
