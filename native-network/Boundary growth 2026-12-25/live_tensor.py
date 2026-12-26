"""Growing, noisy four-neighbour effective geometry with an independent scalar probe."""
import numpy as np, numba as nb, math, csv, sys, json, time
from pathlib import Path
from scipy.optimize import brentq
def rate(b):
    # Positive eigenvalue written as a width rate. No observed volumes enter.
    def eq(h):
        u=np.exp(-3*h)
        return (1-u)**3-b*((3*u+u**3)*(1-u)**2+3*u*u)
    return brentq(eq,0.,1.)
def graph(L,n):
    i,j,k=np.indices((L,L,L))
    z=np.arange(L**3,dtype=np.int32).reshape(i.shape)
    a=np.stack([z,np.roll(z,-1,0),np.roll(z,-1,1),np.roll(z,-1,2)],-1).reshape(-1,4)
    b=np.stack([z,np.roll(z,1,0),np.roll(z,1,1),np.roll(z,1,2)],-1).reshape(-1,4)
    # d0=(1,1,1)/sqrt(3); d1,d2,d3 each reverse two of those signs
    adj=np.vstack((a+L**3,b))
    assert (adj[adj,np.arange(4)]==np.arange(len(adj))[:,None]).all()
    assert (np.diff(np.sort(adj,axis=1),axis=1)>0).all()
    phase=-2*np.pi*n*(j+k)/L
    wave=np.exp(1j*np.r_[phase.ravel(),phase.ravel()+np.pi*n/L])
    assert np.max(np.abs(wave[adj].mean(1)-np.cos(np.pi*n/L)*wave))<1.e-10
    return adj,wave
@nb.njit
def core(adj,wave,seed,omega,b,mix,active,probe,T,omega0,initial,slots,archive):
    np.random.seed(seed)
    N=len(wave)
    state=np.zeros((N,5));state[:,0]=initial
    nxt=state.copy();a0=np.ones(N);a=np.ones(N)
    phi=np.zeros(N,np.complex128);p=phi.copy()
    out=np.zeros((T+1,17))
    sl=np.zeros((T+1,int(round((N/2)**(1/3))),int(round((N/2)**(1/3)))),np.float32)
    L=sl.shape[1]
    for t in range(T+1):
        vs=0.;va=0.;dv=0.;fl=0.;flux=0.
        for i in range(N):
            v=state[i,0]
            a[i]=(v/omega)**(1./3.)
            vs+=v;va+=a[i]
            dv+=state[i,2];fl+=state[i,4]
        if slots[t]>=0:archive[slots[t],:]=a
        mean=va/N
        var=0.;hs=0.;h2=0.;rs=0.;r2=0.;mn=1.e100;mx=0.
        birthsum=0.;coef=0.j;norm=0.;pm=0.j;gs=0.;sumv=0.;mom=0.j
        for i in range(N):
            ai=a[i];v=state[i,0];var+=(ai-mean)**2
            h=math.log(ai/a0[i]);hs+=h;h2+=h*h
            mn=min(mn,ai);mx=max(mx,ai)
            ds0=0.;ds1=0.;ds2=0.;ds3=0.;ds4=0.;lap=0.;du=0.j
            for r in range(4):
                j=adj[i,r];aj=a[j]
                c=mix/(4*max(1.,ai,aj)**2)
                ds0+=c*(state[j,0]-v)
                ds1+=c*(state[j,1]-state[i,1])
                ds2+=c*(state[j,2]-state[i,2])
                ds3+=c*(state[j,3]-state[i,3])
                ds4+=c*(state[j,4]-state[i,4])
                lap+=math.sqrt(aj)-math.sqrt(ai)
                if t>probe:du+=.5*(ai+aj)*(phi[j]-phi[i])
            # Three-curvature of a conformally flat metric, a=psi^2.
            rr=-12*lap/(ai*ai*math.sqrt(ai))
            rs+=rr;r2+=rr*rr
            # Momentum kick for a minimally coupled wave. c_light=1/2, graph Laplacian 6(P-I).
            if t==probe:
                phi[i]=wave[i]
                half=0j
                for r in range(4):
                    j=adj[i,r]
                    half+=.5*(ai+a[j])*(wave[j]-wave[i])
                p[i]=-1j*omega0*ai**2*wave[i]+.1875*half
            elif t>probe:p[i]+=.375*du
            if t>=probe:
                coef+=phi[i]*wave[i].conjugate();norm+=abs(phi[i])**2
                pm+=p[i]*wave[i].conjugate()
                mom+=p[i]
            if t<T:
                # Exchange before reaction, then inject local independent new trials.
                x=v+ds0;y=state[i,1]+ds1;z=state[i,2]+ds2
                B=np.random.poisson(b*(x if active else omega))
                birthsum+=B
                nxt[i,0]=x+3*B+3*z+state[i,4]+ds4
                nxt[i,1]=y+B
                nxt[i,2]=z+y+B
                nxt[i,3]=B
                nxt[i,4]=state[i,3]+ds3
                sumv+=nxt[i,0]
        if t<T:
            assert abs(sumv-vs-(3*birthsum+3*dv+fl))<1.e-8*vs
        for i in range(L):
            for j in range(L):sl[t,i,j]=a[(i*L+j)*L]/mean
        out[t,0]=(vs/(N*omega))**(1/3);out[t,1]=mean;out[t,2]=math.sqrt(var/N)/mean
        out[t,3]=mn;out[t,4]=mx;out[t,5]=hs/N;out[t,6]=math.sqrt(max(0.,h2/N-(hs/N)**2))
        out[t,7]=rs/N;out[t,8]=math.sqrt(r2/N);out[t,9]=birthsum
        out[t,10]=coef.real/N;out[t,11]=coef.imag/N;out[t,12]=math.sqrt(max(0.,norm/N-abs(coef/N)**2))
        out[t,13]=pm.real/N;out[t,14]=pm.imag/N;out[t,15]=abs(mom)/N;out[t,16]=vs
        if t<T:
            if t>=probe:
                for i in range(N):
                    mid=.5*(state[i,0]+nxt[i,0])/omega
                    phi[i]+=p[i]/mid
            state,nxt=nxt,state
            a,a0=a0,a
    return out,sl

from live_model import headers
def curvature(adj,arc,H,steps):
    u=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/math.sqrt(3)
    pairs=[(i,j) for i in range(4) for j in range(4) if i!=j]
    xyz=np.array([u[i]-u[j] for i,j in pairs]);x,y,z=xyz.T
    design=np.array([x,y,z,x*x/2,y*y/2,z*z/2,x*y,x*z,y*z]).T
    inv=np.linalg.pinv(design)
    assert np.max(abs(inv@design-np.eye(9)))<1e-12
    neigh=np.stack([adj[adj[:,i],j] for i,j in pairs],axis=1)
    assert (np.diff(np.sort(neigh,axis=1),axis=1)>0).all()
    for t in steps:
        a=arc[t];f=np.log(a);h=(np.log(arc[t+1])-np.log(arc[t-1]))/2
        hd=np.log(arc[t+1])-2*f+np.log(arc[t-1])
        # An overall reversal of local bond directions changes both gradients' signs only.
        D=(f[neigh]-f[:,None])@inv.T
        dh=(h[neigh]-h[:,None])@inv[:3].T
        g=D[:,:3]
        P=-D[:,[[3,6,7],[6,4,8],[7,8,5]]]+g[:,:,None]*g[:,None,:]-.5*(g*g).sum(1)[:,None,None]*np.eye(3)
        spat=(np.trace(P,axis1=1,axis2=2)[:,None,None]*np.eye(3)-P)/(4*a[:,None,None]**2)
        ds=spat+(h*h-H**2)[:,None,None]*np.eye(3)
        pieces=np.column_stack([3*(hd+h*h-H**2)**2,(ds**2).sum((1,2)),(dh**2).sum(1)/a**2])/(6*H**4)
        terms=np.average(pieces,weights=a**3,axis=0)
        yield [t,np.mean(a**3)**(1/3),a.std()/a.mean(),np.average(h,weights=a**3)/H,*np.sqrt(terms),np.sqrt(terms.sum()),np.sqrt(np.mean(pieces.sum(1)))]
def experiment(L,seed,spread,active,replay):
    H=rate((20/L)**3/8192);b=(20/L)**3/8192;T=round(6.4/H);launch=round(1.45/H)
    adj,wave=graph(L,3);n=len(wave)
    initial=4096*(1+spread*np.random.default_rng(294+seed).uniform(-1.,1.,n))
    steps=np.rint(np.linspace(launch,T-1,6)).astype(int)
    slots=np.full(T+1,-1,np.int32)
    for t in steps:slots[t-1:t+2]=0
    slots[slots==0]=np.arange(sum(slots==0))
    archive=np.empty((slots.max()+1,n))
    freq=.5*math.pi*math.sqrt(3)*3/L
    out,_=core(adj,wave,seed,4096,b,.5,active,launch,T,freq,initial,slots,archive)
    if replay>=0:
        old=np.loadtxt('expanding/'+str(replay)+'.csv',delimiter=',',skiprows=1)
        assert np.allclose(out[:,0],old[:,1],rtol=1e-10,atol=1e-12)
        assert np.allclose(out[:,10:12],old[:,11:13],rtol=1e-10,atol=1e-12)
    a=out[:,0];x=freq/(a[launch]*H)
    frozen=math.sin(x)/x-1j*(math.sin(x)-x*math.cos(x))/x**2
    amp=out[-1,10]+1j*out[-1,11]
    extra=[out[0,2],abs(amp-frozen)/abs(frozen),out[-1,12]/abs(frozen)]
    for row in curvature(adj,{t:archive[slot] for t,slot in enumerate(slots) if slot>=0},H,steps):
        yield [L,seed,spread,int(active),H,*row,*extra]
if __name__=='__main__':
    with open('live_tensor.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('L seed initial_spread active H tick a length_cv rate_ratio temporal spatial mixed total unweighted initial_length_cv wave_error leakage'.split())
        for pars in [(20,121,0.,True,0),(20,121,0.,False,1),(20,775,.9,True,-1),(36,213,.9,True,-1),(40,121,0.,True,4),(48,1701,0.,True,9)]:
            for r in experiment(*pars):w.writerow(r)
            f.flush();print(pars,np.round(r[5:],5),flush=True)
