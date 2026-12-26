"""Constraint-satisfying initial data with unequal areas and volumes.
p=0 gives a nonstandard normal slicing of constant-curvature spacetime."""
from layers import *
def uneven(n,a,freq,p):
    x=np.arange(n)*2*np.pi/n
    X=0*x;s=a*np.cos(freq*x);P=p*s
    v=-a*freq*np.sin(freq*x);r=p*v
    # Y=u^2-1-v^2; dY/ds+3Y=r^2. No extra constant * exp(-3s).
    Y=p*p*freq**2*((a*a-s*s)/3+2*s/9-2/27)
    u=np.sqrt(1+v*v+Y)
    k=(3-u*u-2*freq**2*s+3*v*v+r*r)/(2*u)
    return np.stack([X,s,P,k,u,np.zeros(n),v,r])
def test(name,n,a,freq,p,T):
    y=uneven(n,a,freq,p)
    dx=2*np.pi/n;t=0.;rows=[];steps=0
    path=here/(name+'_'+str(n)+'.npz')
    shots={}
    for end in np.linspace(0,T,25):
        while t<end-1e-12:
            dt=min(.52*dx*np.exp(y[0].min()),.018/max(1,abs(y[3:6]).max()),end-t)
            if not dt>1.e-9:raise ArithmeticError((name,n,t,dt))
            y=step(y,dt,dx,3.)
            t+=dt;steps+=1
        if n==4096:shots[str(end)]=y.copy()
        rows.append(dict(case=name,n=n,t=end,steps=steps,**diagnostic(y,dx,3.)))
    if shots:
        with open(path,'xb') as f:np.savez(f,**shots)
    print(name,n,'start/end',*[[round(r[k],9) for k in ('Hmin','Hmax','Rrms','Rmax','volratio','horizonCells','Hamiltonian')] for r in (rows[0],rows[-1])],flush=True)
    return rows
if __name__=='__main__':
    for params in [('unequal',.65,1,1.,3.),('clock',.3,4,0.,.2),('dip',.3,4,.15,.2)]:
        name,a,f,p,T=params
        allrows=[]
        for n in (512,1024,2048,4096,8192):
            allrows+=test(name,n,a,f,p,T)
        write(here/(name+'.csv'),allrows)
