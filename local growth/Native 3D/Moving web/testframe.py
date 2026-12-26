"""Convergence and an angular diagnostic for the classical metric control.
Dense periodic derivative matrices avoid repeated small FFT startup."""
import frame as fr
from frame import *
from functools import lru_cache
import metric
from pathlib import Path
folder=Path(__file__).resolve().parent

@lru_cache(None)
def Dmat(n,L):
    j=np.arange(n)
    k=(j[:,None]-j[None,:])
    x=np.where(k==0,1,k)
    return np.where(k==0,0,(np.pi/L)*(-1.)**x/np.sin(np.pi*x/n))
def DM(f,i,L):
    n=len(f)
    X=f.reshape((-1,n,int(np.prod(f.shape[i+1:]))))
    return (Dmat(n,L)@X).reshape(f.shape)

def fastsetup():
    x=init(start(11));c=Control(8.)
    a=fr.rhs(x,c,0)
    fr.D=DM;metric.D=DM
    err=abs(fr.rhs(x,c,0)-a).max()
    if err>1e-10:raise ValueError(err)
    print('derivative comparison',err,flush=True)

def run(out,n,sub):
    z=init(start(n))
    c=Control(8.)
    dt=.4/sub
    reach=0.;u=speed(z,8)
    rows=[];ts=time.perf_counter()
    for t in range(46):
        if t:
            for i in range(sub):z=step(z,c,0,dt)
            v=speed(z,8);reach+=.4*min(u,v);u=v
        d=c.readings(z[:2],0)
        err=max(d['energy'],d['momentum'])
        rows.append(dict(j=t,reach=reach,**d))
        if t%5==0 or reach>=1:
            print(n,sub,t,round(reach,4),err,round(time.perf_counter()-ts,2),flush=True)
            np.save(out/f'n{n}_s{sub}_j{t}.npy',z)
        if err>.05 or reach>=1:break
    write(out/f'n{n}_s{sub}.json',rows)

if __name__=='__main__':
    fastsetup()
    out=folder/('testframe_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    print(out,flush=True)
    run(out,21,4)
    run(out,17,2)
