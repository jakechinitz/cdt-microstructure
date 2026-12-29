# w = effective layers (background b), F = connected full width at half height above the thinnest layer, r1 = neighbour correlation. usage: width2.py drop prefix...
import sys,glob,numpy as np
def rd(p):
    r=[]
    for f in sorted(glob.glob(p+'_0*.vol')):r+=[list(map(float,l.split(','))) for l in open(f) if l.strip()]
    return np.array(r)
def act(x):
    x=x-x.mean();n=len(x);m=1<<int(np.ceil(np.log2(2*n)));f=np.fft.rfft(x,m);c=np.fft.irfft(f*np.conj(f),m)[:n]/n;c/=c[0];t=1.
    for k in range(1,n//2-1,2):
        q=c[k]+c[k+1]
        if q<0:break
        t+=2*q
    return max(t,1)
def fw(V):
    o=[]
    for v in V:
        v=v-v.min();h=v.max()/2;a=[]
        for p in np.flatnonzero(v==v.max()):
            s=0.
            for d in(1,-1):
                k=0
                while k<len(v) and v[(p+d*(k+1))%len(v)]>=h:k+=1
                x,y=v[(p+d*k)%len(v)],v[(p+d*(k+1))%len(v)];s+=k+((x-h)/(x-y) if k<len(v) else 0)
            a.append(min(s,len(v)))
        o.append(np.mean(a))
    return np.array(o)
def r1(V):
    v=V-V.mean(1)[:,None];return (v*np.roll(v,1,1)).sum(1)/(v*v).sum(1)
def pe(V,b):
    e=np.maximum(V-b,0);return e.sum(1)**2/(e**2).sum(1)
if __name__=='__main__':
    drop=float(sys.argv[1]);g=np.random.default_rng(0)
    for p in sys.argv[2:]:
        r=rd(p)
        if not len(r):print(p,'none');continue
        s0=r[0,0];r=r[int(len(r)*drop):];V=r[:,5:];S=np.array([g.permutation(v) for v in V[::5]]);o=[]
        for x in(pe(V,16),fw(V),r1(V)):t=act(x);o.append((x.mean(),x.std()*(t/len(x))**.5,len(x)/t))
        print('%-14s sweeps %6d | effective layers %.2f +- %.2f | connected width %.2f +- %.2f (shuffled %.2f) | neighbour link %.2f +- %.2f | looks %.0f %.0f %.0f | thinnest %.0f'%(p.split('/')[-1],r[-1,0]-s0,*o[0][:2],*o[1][:2],fw(S).mean(),*o[2][:2],o[0][2],o[1][2],o[2][2],V.min(1).mean()))
