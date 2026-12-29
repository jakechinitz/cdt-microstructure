"""Independent reduced-action diagnostic. No geometry process or writes to live folders."""
import psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
import json, math,numpy as np
from pathlib import Path
from numba import njit
here=Path(__file__).resolve().parent
fc=here.parents[4]/'Free webs 2026-12-26'/'Five channels'
params=json.loads((fc/'fit_local_action.json').read_bytes())
@njit
def loc(n,l,r,k,m,p):
    return k*((n-l)**2/(n+l)+(n-r)**2/(n+r))+m*n**(1./3.)+p*math.log(n)
@njit
def run(init,k,m,p,seed,total):
    np.random.seed(seed)
    v=init.copy()
    out=np.zeros((total//1000,40))
    menu=(15.,60.,200.,400.)
    for t in range(total):
        i=np.random.randint(40);j=(i+np.random.randint(2,39))%40
        q=menu[np.random.randint(4)]*np.random.randn()
        x=v[i]+q;y=v[j]-q
        if x>12 and y>12:
            l,r=v[i-1],v[(i+1)%40];u,w=v[j-1],v[(j+1)%40]
            e=loc(x,l,r,k,m,p)+loc(y,u,w,k,m,p)-loc(v[i],l,r,k,m,p)-loc(v[j],u,w,k,m,p)
            if e<=0 or np.random.random()<math.exp(-e):v[i]=x;v[j]=y
        if t%1000==999:out[t//1000]=v
    return out
def measures(z):
    a=z-z.min(-1,keepdims=True);n=len(z)
    x=(a+np.roll(a,1,1)+np.roll(a,-1,1))/3
    active=x>=x.max(1)[:,None]/2
    single=(active & ~np.roll(active,1,1)).sum(1)==1
    p=a.argmax(1)
    w=np.zeros(n)
    for direction in (-1,1):
        v=a[np.arange(n)[:,None],(p[:,None]+direction*np.arange(40))%40]
        h=v[:,0]/2
        q=(v<h[:,None]).argmax(1)
        assert min(q)>0
        top=v[np.arange(n),q-1]
        w+=q-1+(top-h)/(top-v[np.arange(n),q])
    v=np.cumsum(np.c_[np.zeros(n),z,z[:,:9]],axis=1)
    return np.c_[w, single,(v[:,10:]-v[:,:-10]).max(1)/z.sum(1),z.sum(1)**2/(z*z).sum(1)]
def avg(z):
    n,t,L=z.shape
    s=measures(z.reshape(-1,L)).reshape(n,t,-1).mean(1)
    return np.array([s.mean(0),s.std(0,ddof=1)/np.sqrt(n)])
def main():
    u=np.arange(40)-19.5
    hump=np.cos(np.clip(u/(.545*16000**.25),-np.pi/2,np.pi/2))**3
    h=hump/hump.sum()*14000+50
    starts={'one':h,'flat':np.full(40,400.),'two':(np.roll(h,-10)+np.roll(h,10))/2}
    for index,key in enumerate(['16k web2|no size term','16k web2|with ln N','16k web1|no size term']):
        for j,(name,initial) in enumerate(starts.items()):
            data=np.array([run(initial,*params[key],50000*index+300*j+r+501,200000) for r in range(96)])
            assert np.max(abs(data.sum(-1)-16000))<1e-6
            for start,stop in [(10,24),(100,150),(150,200)]:
                mean,se=avg(data[:,start:stop])
                print(key,name,stop,mean.round(4),se.round(4),flush=True)
if __name__=='__main__':main()
