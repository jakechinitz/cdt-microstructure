# Same angle sum as neigh.py, exact derivatives, small blocks. w = cross-size of one block = mu * (size of the region)
import os;os.environ['JAX_PLATFORMS']='cpu'
import jax,jax.numpy as jn,numpy as np;jax.config.update('jax_enable_x64',True)
from scipy.integrate import solve_ivp
import neigh
src=open('neigh.py').read().split("def one(")[0].split('from scipy.optimize import fsolve')[1].replace('np.','jn.').replace('jn.asarray(z,complex)','jn.asarray(z,dtype=complex)').replace('jn.asarray(b*c-dot[0]**2,complex)','jn.asarray(b*c-dot[0]**2,dtype=complex)')
src=src.replace("A2=jn.where(q.real<0,1j*jn.sqrt(jn.abs(q)),jn.sqrt(jn.abs(q)))","A2=UP*jn.sqrt(q*UP**2)").replace("z=jn.where((abs(z.imag)<1e-13)&(z.real<0),z.real+0j,z);","")
def build(real):
    ns={'jn':jn,'UP':1j if real else 1.};s=src
    exec(s,ns);return ns['slab']
def smooth(x,ts,e,k,M):                # each place: w'^2 = 2M/w + w^2 + E ; stretch of the gap from its derivative
    w0=1+e*np.cos(k*x);p=-e*k*np.sin(k*x);pp=-e*k*k*np.cos(k*x);E=p*p;v=np.sqrt(2*M/w0+w0**2+E);n=len(x)
    def f(t,y):
        w,v,q=y.reshape(3,n);return np.r_[v,-M/w**2+w,((-M/w**2+w)*q+pp)/v]
    s=solve_ivp(f,(0,max(ts)),np.r_[w0,v,np.ones(n)],t_eval=ts,rtol=1e-11,atol=1e-12);return s.y.reshape(3,n,-1)
def run(n,L,e,M,tau,steps,mu,Lam=3.,kick=0.):
    slab=build(True);k=2*np.pi/L;x=np.arange(n)*L/n;h=L/n;g,wt=np.polynomial.legendre.leggauss(8);ts=np.arange(steps+2)*tau
    W=smooth(x,ts,e,k,M)[0]*mu;X=sum(a*h/2*smooth(x+h/2*(1+y),ts,e,k,M)[2] for y,a in zip(g,wt));T2=-tau**2*jn.ones(n)
    def act(mid,old,new):
        c=lambda v:(v[:n],v[n:]);(w,X1),(w0,X0),(w2,X2)=c(mid),c(old),c(new)
        a,Va=slab(w0,X0,w,X1,T2,jax.lax.stop_gradient(-tau**2+X0*X1));b,Vb=slab(w,X1,w2,X2,T2,jax.lax.stop_gradient(-tau**2+X1*X2))
        return jn.imag(a+b-Lam*(Va+Vb))/(tau*mu**2)
    eom=jax.jit(jax.grad(act,0));jac=jax.jit(jax.jacfwd(jax.grad(act,0),2))
    o=[np.r_[W[:,0],X[:,0]],np.r_[W[:,1],X[:,1]]]
    if kick:o[1][:n]*=1+kick*(-1.)**np.arange(n)
    r0=float(abs(np.array(eom(o[1],o[0],np.r_[W[:,2],X[:,2]]))).max())
    for s in range(steps):
        z=o[-1]**2/o[-2]
        for it in range(12):
            r=np.array(eom(o[-1],o[-2],z));dz=np.linalg.solve(np.array(jac(o[-1],o[-2],z)),-r);z=z+dz
            if abs(dz/z).max()<1e-12:break
        if not np.isfinite(z).all() or abs(z/o[-1]-1).max()>.5:print('     stopped at step',s,'residual',abs(r).max());break
        o.append(z)
    return ts[:len(o)],np.array(o),W,X,r0
if __name__=='__main__':
    for real,sg in ((False,1),(True,-1)):
        s,v=build(real)(jn.ones(1),jn.ones(1),1.1*jn.ones(1),1.1*jn.ones(1),(sg*.09+.0025)*jn.ones(1),(sg*.09+.0025+1.1)*jn.ones(1));print('check',s,v)
    L,e,M=3.2,.3,.5
    print('1. real time, H=1. starting sizes 1.3 and 0.7')
    for n,tau,mu in ((8,.05,.2),(16,.025,.1),(32,.0125,.05),(64,.00625,.025)):
        t,o,W,X,r0=run(n,L,e,M,tau,int(1.5/tau),mu);j=n//2;rate=lambda A,s,m:np.log(A[s+1][m]/A[s][m])/tau
        print('  planes',n,'step',tau,' reached %.2f'%t[-1],' equations on the smooth solution off by %.1e'%r0)
        for tt in (0,.5,1.,1.45):
            s=int(round(tt/tau))
            if s+1<len(o):print('     time %.2f  size ratio %.4f (smooth %.4f)   rate difference small minus large %.4f (smooth %.4f)'%(tt,o[s][0]/o[s][j],W[0,s]/W[j,s],rate(o,s,j)-rate(o,s,0),rate(W.T,s,j)-rate(W.T,s,0)))
