"""Equal physical site volumes. Canonical rate h, integer linear size k, signed pending fraction f."""
from tiles import *
from itertools import combinations
def initial(m,start):
    x,y,z=(np.indices((m,)*3)+.5)*2*np.pi/m
    c=(np.sin(x+.16)+.75*np.cos(y-.33)+.55*np.sin(z+.61)+.32*np.cos(x+y-z))/2.62
    if start=='mixed':return .85+.70*c
    if start=='fast':return 2+.70*c
    if start=='rest':return 0*c
    if start=='uniform':return 0*c+.85
    raise ValueError(start)
def lap(x):
    # Positive FCC Laplacian. Six undirected nearest neighbour directions.
    s=12*x
    for sign in [-1,1]:
        for i in range(3):s-=np.roll(x,sign,axis=i)
        for i,j in combinations(range(3),2):s-=np.roll(x,(sign,-sign),axis=(i,j))
    return s*(.5*(len(x)/3.)**2)
def force(k,k0,h,vac,link):
    x=np.sqrt(k/k0)
    return .5*vac-1.5*h*h-(2/3)*link*lap(x)/x**5
def measure(k,k0,h,f,prev,delta,t,active):
    a=k/k0
    vol=a**3;d=vol/vol.sum();y=np.log(a)
    R=8*lap(np.sqrt(a))/a**2.5
    dh=(np.log(a)-np.log(prev/k0))/delta
    sd=lambda z:np.sqrt(np.sum(d*(z-np.sum(d*z))**2))
    return dict(time=t,L=vol.mean()**(1/3),sites=16*sum(int(x)**3 for x in k.ravel()),rate=np.sum(h*d),spread=sd(h),
        measured=np.log(vol.mean()/((prev/k0)**3).mean())/(3*delta),local_spread=sd(dh),sigma=sd(y),
        residual=np.sqrt(np.sum(d*(R/2+3*h*h-active)**2)),R=np.sqrt(np.sum(d*R*R)),pending=abs(f).max(),lo=k.min(),hi=k.max())
def run(m,k0,vac=3.,start='mixed',link=1.,T=3,dt=.01,mode='count',snapshot=.25):
    steps=int(round(T/dt));outstep=int(round(snapshot/dt));assert steps%outstep==0
    k=np.full((m,)*3,k0,dtype=np.float64 if mode=='float' else np.int64)
    h=initial(m,start);f=np.zeros_like(h)
    prev=k.copy();rows=[];states=[];mins=0;removals=0
    for i in range(steps+1):
        if not i%outstep:
            rows.append(measure(k,k0,h,f,prev,snapshot,i*dt,vac));prev=k.copy()
        states.append(k.copy())
        if i==steps:break
        # Heun step for the canonical rate at current count, trapezoid in the two endpoint forces.
        g=force(k,k0,h,vac,link);w=h+dt*g
        if mode!='blocked':
            # An explicit second-order drift of linear count. Pending amount is used only to issue whole moves.
            f+=dt*k*(h+.5*dt*(g+h*h))
            jump=f.copy() if mode=='float' else np.rint(f).astype(np.int64)
            mins+=int((k+jump<1).sum());jump=np.maximum(jump,1-k)
            removals+=int((jump<0).sum());k+=jump;f-=jump
            if mins:raise ValueError('minimum capacity hit')
        h+=.5*dt*(g+force(k,k0,w,vac,link))
        assert np.isfinite(h).all() and np.max(abs(f))<=.5000001
    return dict(m=m,k0=k0,vac=vac,start=start,link=link,T=T,dt=dt,mode=mode,rows=rows,removals=removals),np.stack(states)
def summarize(d):
    row=d['rows'];a,b=row[-5],row[-1]
    return [round(float(x),6) for x in [b['L'],np.log(b['L']/a['L']),b['measured'],b['rate'],b['spread'],b['local_spread'],b['sigma'],b['R']]]
if __name__=='__main__':
    o=dest('history')
    cases={f'k{i}':dict(k0=i) for i in [1,2,4,8,16,32,64,128]}
    cases.update(control=dict(mode='float'),blocked=dict(mode='blocked'),fast=dict(start='fast'),rest=dict(start='rest'),
        low=dict(vac=.75,T=6),zero=dict(vac=0.),nolink=dict(link=0.),uniform=dict(start='uniform'),half=dict(dt=.005),
        long=dict(T=8,k0=4),finer=dict(m=12,k0=128),finezero=dict(m=12,k0=128,vac=0.))
    for name,kw in cases.items():
        d,k=run(**(dict(m=6,k0=32)|kw));save(o/(name+'.json'),d)
        print(name,summarize(d),flush=True)
        if name in ('k1','k2','k4','k8','k16','uniform','zero'):
            with (o/(name+'.npz')).open('xb') as f:np.savez_compressed(f,k=k)
