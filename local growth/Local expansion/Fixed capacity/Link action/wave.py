"""Stagger physical propagation symmetrically around count changes."""
from predict import *
import time
from scipy.fft import rfftn,irfftn
def reference(n=21):
    # same Fourier control as the archived 21-cubed reference through t=.5. Extra eighth-time snapshots.
    grid=np.indices((n,)*3).reshape(3,-1).T/n
    h=initial(n,'mixed') # replaced by values on the reference nodes, not block centres
    x,y,z=grid.T*2*np.pi
    h=(.85+.70*(np.sin(x+.16)+.75*np.cos(y-.33)+.55*np.sin(z+.61)+.32*np.cos(x+y-z))/2.62).reshape(h.shape)
    u=np.ones_like(h);v=1.5*h
    q,p=start(grid).reshape((2,n,n,n))
    f=np.fft.fftfreq(n)*n;k=np.stack(np.meshgrid(f,f,f[:n//2+1],indexing='ij'))
    symbol=-(2*np.pi/3)**2*np.einsum('axyz,ab,bxyz->xyz',k,2*np.eye(3)-.5,k)
    def D(x):return irfftn(symbol*rfftn(x),s=u.shape)
    dt=.0025
    def kick(b):
        a=np.cbrt(u)
        v[:]+=b*(2.25*u+D(a)/(a*a));a*=a
        p[:]+=.5*b*(D(a*q)+a*D(q)-q*D(a))
    ans=[q.copy()]
    for j in range(4):
        kick(.5*dt)
        for i in range(50):
            u+=.5*dt*v;q+=dt*p/(u*u);u+=.5*dt*v
            kick(.5*dt if i==49 else dt)
        ans.append(q.copy())
    return np.array(ans)
class ParallelTree(cKDTree):
    def query(self,*args,**kw):return super().query(*args,**kw,workers=3)
def simulate(hist,ref,mid=True):
    import moving
    moving.cKDTree=ParallelTree
    m=len(hist[0]);k0=int(hist[0,0,0,0]);k=hist[0];G=both(mesh(k));x=pos(k)%1
    z=start(x);C=4*(2*m*k0/3)**2
    rows=[];moves=0;clock=time.perf_counter()
    def check(j,side):
        r=read(z,x,G,C,ref[j]);r.update(t=j/8,side=side,sites=len(G),moves=moves,seconds=time.perf_counter()-clock)
        assert abs(r['meanp'])<1.e-8 and np.isfinite(r['error'])
        rows.append(r);print(m,k0,j,side,round(r['error'],6),r['sites'],round(r['seconds'],2),flush=True)
    check(0,'start')
    for i,new in enumerate(hist[1:],1):
        change=np.any(new!=k)
        step(z,G,.005,C)
        if (2*i-1)%25==0:check((2*i-1)//25,'before')
        if not mid:step(z,G,.005,C)
        if change:
            x,z=remap(k,new,x,z);k=new;del G
            G=both(mesh(k));moves+=1
        if mid:
            if (2*i-1)%25==0:check((2*i-1)//25,'after')
            step(z,G,.005,C)
        if i%25==0:check(2*i//25,'end')
    return dict(m=m,k0=k0,mid=mid,rows=rows)
if __name__=='__main__':
    o=out('waves')
    ref=reference()
    err=np.max(abs(ref[::2]-np.load(spec)['ref'][:3,2]))
    print('reference agreement',err,flush=True);assert err<1e-9
    save(o/'check.json',dict(maxdiff=err))
    for arg in sys.argv[1:]:
        m,k=map(int,arg.split(','))
        d,hist=run(m,k,T=.5)
        info=simulate(hist,ref)
        save(o/f'w{m}_{k}.json',info)
