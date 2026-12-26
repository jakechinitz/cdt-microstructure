"""Release a prepared boundary state with identical size/shape weights, changing only phase."""
from root import graph
from scipy.sparse import diags
from scipy.special import jv
import numpy as np,csv
def go(N,k,kind,r,wr):
    A,n,B,z,d=graph('pair',N); V=n+2
    T=2*n+4/3
    q=-2*r
    u=np.load(f'{kind}{k}.npy')
    f=np.pad(u,(0,len(n)-len(u)))
    init=np.stack([f,f*(-1.)**n],axis=1)
    psi=init
    J=q*V;H=diags(J)-A;rad=A@np.ones(len(n))
    lo=min(J-rad);hi=max(J+rad)
    s=(hi-lo)*.501;m=.5*(hi+lo)
    P=(H-diags(np.full(len(n),m)))/s
    times=np.array([.25,.5,.75,1.])
    order=int(s+16*np.cbrt(s)+32)
    idx=np.arange(order+1)
    cf=2*jv(idx[:,None],times*s);cf[0]*=.5
    cf[(idx%4==1)|(idx%4==2)]*=-1
    a=init;b=P@a
    v=np.zeros((len(times),len(n),2),complex)
    for i in range(order+1):
        if i>=2:a,b=b,2*(P@b)-a
        phase=v.imag if i%2 else v.real
        for j,c in enumerate(cf[i]):
            if abs(c)>1e-16:phase[j]+=c*(b if i else a)
    for j,sign in enumerate(['positive','alternating']):
        Y0=f**2@V
        E=init[:,j]@(H@init[:,j]);D=2+(init[:,j]@(A@init[:,j]))/Y0
        for t,state in zip(times,v[:,:,j]):
            p=abs(state)**2
            assert abs(p.sum()-1)<1e-9 and abs(state.conj()@(H@state)-E)<1e-8
            Y=p@V
            wr.writerow([N,k,kind,r,sign,Y0,D,E/Y0,t,Y/Y0,p@d/Y,p[n>N-10].sum()])
        print(N,k,kind,r,sign,round(Y0,5),round(Y/Y0,5),p[n>N-10].sum(),flush=True)
with open('signs.csv','x',newline='') as f:
    w=csv.writer(f);w.writerow('N prepCap rule r phase Y0 loss EperV t ratio rough last10'.split())
    for r in [.85,.99]:
        for n in [160,256]:
            for tag,k in [('total',32),('per_port',32)]:go(n,k,tag,r,w)
            f.flush()
