"""Exploratory moving-coordinate formulation of the fixed-background control."""
import os,sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'Readiness'))
from crossing import *
from metric import dot,D,seed

def grad(x,L):
    return np.stack([D(x,i,L) for i in AX],axis=3)

def init(x):
    y=np.zeros((3,)+x.shape[1:])
    y[:2]=x
    y[2,...,0,0]=1.
    return y

def clock(z):
    return z[2,...,0,0],z[2,...,1,:]

def rhs(z,c,vac):
    L=c.length
    g,v,tmp=z
    a,b=clock(z)
    inv,con,ric=c.geometry(g)
    theta=.5*trace(inv@v)
    da=grad(a,L)
    db=grad(b,L)
    dd=grad(da,L)-dot('kij,k->ij',con,da)
    def adv(x):
        return sum(ext(b[...,i])*D(x,i,L) for i in AX)
    def lie(x):return adv(x)+2*sym(db@x)
    out=np.zeros_like(z)
    out[0]=ext(a)*v+lie(g)
    out[1]=ext(a)*(2*(vac*g-ric)+v@inv@v-ext(theta)*v)+2*dd+lie(v)
    drift=np.mean(a*theta)
    out[2,...,0,0]=a*(a*theta-drift)+np.sum(b*da,axis=-1)
    out[2,...,1,:]=dot('i,ij->j',b,db)+(a*a)[...,None]*dot('ij,kij->k',inv,con)-a[...,None]*dot('ij,j->i',inv,da)
    return out

def step(z,c,vac,dt):
    k=rhs(z,c,vac)
    l=rhs(z+dt/2*k,c,vac)
    m=rhs(z+dt/2*l,c,vac)
    n=rhs(z+dt*m,c,vac)
    return z+dt/6*(k+2*l+2*m+n)

def speed(z,L):
    a,b=clock(z)
    return np.min(a/np.sqrt(np.linalg.eigvalsh(z[0])[...,-1])-np.linalg.norm(b,axis=-1))/L

def pilot(n):
    out=output('frame')
    z=init(start(n)); c=Control(8.)
    reach=0.;u=speed(z,8)
    rows=[]
    for t in range(51):
        if t:
            for i in range(4):z=step(z,c,0,.1)
            v=speed(z,8)
            reach+=.4*min(u,v)
            u=v
        d=c.readings(z[:2],0)
        err=max(d['energy'],d['momentum'])
        rows.append(dict(j=t,reach=reach,**d))
        if t%5==0:print(t,reach,err,flush=True)
        if t in (0,5,10,20,30,40) or reach>=1:np.save(out/f'n{n}j{t}.npy',z)
        if err>.05 or reach>=1:break
    write(out/f'n{n}.json',rows)
if __name__=='__main__':pilot(int(sys.argv[1]))
