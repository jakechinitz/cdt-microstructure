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
def core(adj,wave,seed,omega,b,mix,active,probe,T,omega0):
    np.random.seed(seed)
    N=len(wave)
    state=np.zeros((N,5));state[:,0]=omega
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
                c=mix/(4*max(ai,aj)**2)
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
def solve(L=20,seed=121,omega=4096,mix=.5,active=True,n=3,scale=1.,duration=6.4):
    b=scale*(20/L)**3/8192
    H=rate(b);T=round(duration/H);launch=round(1.45/H)
    freq=.5*math.pi*math.sqrt(3)*n/L
    adj,wave=graph(L,n)
    out,sl=core(adj,wave,seed,omega,b,mix,active,launch,T,freq)
    a=out[:,0];i=launch;t=np.arange(T+1);C=out[:,10]+1j*out[:,11]
    # Continuum de Sitter benchmark with unit amplitude and initial derivative -i*freq/a.
    x0=freq/(H*a[i]);x=x0*np.exp(-H*(t-i))
    f=lambda x:np.cos(x)+x*np.sin(x)
    g=lambda x:np.sin(x)-x*np.cos(x)
    A=np.sin(x0)/x0-1j*g(x0)/x0**2
    B=-np.cos(x0)/x0+1j*f(x0)/x0**2
    assert abs(A*x0*np.cos(x0)+B*x0*np.sin(x0)-1j)<1.e-11
    ref=A*f(x)+B*g(x);ref[:i]=0
    assert abs(ref[i]-1)<1.e-10
    late=np.where(t>=T-1/H)[0]
    edges=np.rint(np.linspace(i,T,6)).astype(int)
    rates=np.diff(np.log(a[edges]))/np.diff(edges)
    rel=abs(C[-1]-A)/abs(A)
    end=late[-1];beg=late[0]
    res=dict(L=L,seed=seed,omega=omega,mix=mix,active=int(active),n=n,b=b,H=H,launch=i,T=T,
        a_end=a[-1],efolds=np.log(a[-1]/a[i]),h_min=rates.min(),h_max=rates.max(),h_mean=np.log(a[-1]/a[i])/(T-i),
        slope_err=max(abs(rates/H-1)),length_cv=out[-1,2],peak_cv=out[i:,2].max(),local_H_noise=np.sqrt(np.mean(out[late,6]**2))/H,
        curvature_rms=np.sqrt(np.mean(out[late,8]**2))/H**2,x0=x0,xend=freq/(H*a[-1]),
        freeze_amp=abs(C[-1]),expected_amp=abs(A),freeze_error=rel,leakage=out[-1,12]/abs(A),
        drift=abs(C[end]-C[beg])/abs(A),trajectory=np.linalg.norm(C[i:]-ref[i:])/np.linalg.norm(ref[i:]),
        min_a=out[:,3].min(),mean_momentum_change=max(abs(out[i:,15]-out[i,15])))
    return res,np.c_[t,out,ref.real,ref.imag],sl
headers="tick a mean_a length_cv min_a max_a local_h sd_h curvature rms_curvature births real imag leaked_rms p_real p_imag p_zero total ref_real ref_imag".split()
def run(folder,tests):
    root=Path(folder);root.mkdir()
    with (root/'summary.csv').open('x',newline='') as f:
        for k,test in enumerate(tests):
            st=time.monotonic();row,tr,sl=solve(**test)
            if not k:w=csv.DictWriter(f,fieldnames=row.keys());w.writeheader()
            w.writerow(row);f.flush()
            np.savetxt(root/f'{k}.csv',tr,delimiter=',',header=','.join(headers),comments='',fmt='%.12g')
            np.savez_compressed(root/f'{k}.npz',relative_length=sl)
            print(k,round(time.monotonic()-st,2),' '.join('%s=%.5g'%(j,row[j]) for j in ['L','H','efolds','slope_err','length_cv','curvature_rms','x0','xend','freeze_error','drift','leakage']),flush=True)
if __name__=='__main__':
    run(sys.argv[1],json.loads(Path(sys.argv[2]).read_text()))
