from layers import *
def trial(name,n,T):
    y=seed(name,n,3.)
    dx=2*np.pi/n;t=0.;steps=0
    rows=[]
    for end in np.linspace(0,T,13):
        while t<end-1.e-12:
            dt=min(.7*dx*np.exp(y[0].min()),.02/max(1,abs(y[3:6]).max()),end-t)
            y=step(y,dt,dx,3.);t+=dt;steps+=1
        rows.append(dict(case=name,n=n,t=end,steps=steps,**diagnostic(y,dx,3.)))
    print(name,n,T,*[rows[-1][k] for k in ('Hmaxerr','Rrms','Rmax','volCV','Hamiltonian','momentum','horizonCells')],flush=True)
    return rows
if __name__=='__main__':
    for n in (4096,10240,20480):
        rows=trial('strong',n,3.)
        write(here/('stress'+str(n)+'.csv'),rows)
