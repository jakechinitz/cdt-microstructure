from shell import *
from scipy.sparse import bsr_matrix
from math import ceil
def cross(B,z,fac,m,D):
    # Cross Gram, linear hopping coefficients and contact correction for all residues.
    L=min(m,D);x=np.arange(-L,D+1);ix=B*L+np.arange(B)
    a=np.exp(-.25*(x[None,:]/sigma/fac[:,None])**2)
    a/=np.linalg.norm(a,axis=1)[:,None]
    out=np.empty((B,4,len(fac),len(fac)))
    mn=np.minimum(x[:-1,None]+1,x)
    ii=np.add.outer(np.arange(len(x)-1),np.arange(len(x))).ravel()
    for i,f in enumerate(a):
        for j,g in enumerate(a):
            p=f*g;u=f[:-1]*g[1:]
            R=power(p,B-2)
            base=np.convolve(np.convolve(p,p),R)
            pos=p*(m+x>0)
            hits=B*(np.convolve(np.convolve(p,pos),R)[ix]-base[ix])
            contacts=B*z*.5*(np.convolve(np.convolve(pos,pos),R)[ix]-base[ix])
            v=np.bincount(ii,weights=(u[:,None]*p*mn).ravel())
            g0=B*np.convolve(np.convolve(u*(x[:-1]+1),p)+.5*z*v,R)[ix]/(1+z*.5)
            g1=B*np.convolve(np.convolve(u,p),R)[ix]
            out[:,:,i,j]=np.array([base[ix],g0,g1,-alpha*c*(3*hits+contacts)]).T
    norm=np.array([np.sqrt(power(f*f,B)[np.r_[ix,ix[-1]+1]]) for f in a]).T
    out/=norm[:-1,None,:,None]
    out[:,[0,3]]/=norm[:-1,None,None,:]
    out[:,1:3]/=norm[1:,None,None,:]
    return out
def matrix(B,z,N,l):
    fac=np.sqrt(2.)**np.arange(-(l//2),l//2+1)
    D=ceil(12*sigma*max(fac))
    tab=np.concatenate([cross(B,z,fac,m,D) for m in range(D+2)])
    n=np.arange(N+1)
    idx=np.minimum(n//B,D+1)*B+n%B
    G,H,H1,R=[tab[idx,k] for k in range(4)]
    H+=H1*(n//B)[:,None,None]
    ev,W=np.linalg.eigh(G)
    Q=W*(np.where(ev>ev[:,-1:]*1e-10,1/np.sqrt(np.maximum(ev,1e-14)),0.))[:,None,:]
    QT=Q.transpose(0,2,1)
    off=QT[:-1]@H[:-1]@Q[1:]
    R=QT@R@Q
    R=.5*(R+R.transpose(0,2,1))
    A=(QT@G[:,:,l//2,None])[:,:,0]*init(B,N)[:,None]
    assert abs(np.linalg.norm(A)-1)<1.e-8
    return off,R,A,Q,fac
def block(X,delta,N):
    first=1 if delta<0 else 0
    return bsr_matrix((X,np.arange(len(X))+max(delta,0),np.clip(np.arange(N+2)-first,0,len(X))),shape=((N+1)*X.shape[1],)*2)
def run(B,z,N,l,out,refs):
    off,R,A,Q,fac=matrix(B,z,N,l)
    T=block(off,1,N);T=T+T.T
    R=block(R,0,N)
    n=np.arange(N+1);V=B+n
    if B==2:
        y,x1,x2,h=build(N)
        Phi=np.exp(-.125*((x1-x2)[:,None]/(fac*sigma))**2)
        for col in Phi.T:col/=np.sqrt(np.bincount(y,weights=col**2)[y])
        Phi=np.einsum('ij,ijk->ik',Phi,Q[y])
        probe=np.random.default_rng(32).normal(size=A.shape)
        u=(Phi*probe[y]).sum(1)
        xx=(Phi*(T@probe.ravel()).reshape(A.shape)[y]).sum(1)
        # Compare matrix element rather than action outside the subspace.
        assert abs(u@(h@u)-u@xx)<1.e-5
    for r in [.99,.85,1.]:
        for law in (['off','full'] if B==27 else ['off']):
            diag=-2*r*V
            H=T
            if law=='full':
                diag=diag-alpha*(2*np.pi+3*c)*n
                H=H+R
            # analytically ||A|| relative bound in [-2V,2V], rem norm <= 162 alpha |c|
            lo=min(diag-2*V)-12;hi=max(diag+2*V)+12
            m=(lo+hi)*.5;s=.501*(hi-lo)
            mat=H*(1/s)
            dp=np.repeat((diag-m)/s,l)
            def mv(a):return mat@a+dp*a
            t=np.arange(0.,1.51 if r==.85 else 2.01,.25)
            jj=np.arange(int(t[-1]*s+18*np.cbrt(t[-1]*s)+42))
            cf=2*jv(jj[:,None],t*s)
            cf[0]*=.5;cf[1::4]*=-1;cf[2::4]*=-1
            a=A.ravel();b=mv(a)
            mean0=a@b
            v0=s*s*np.linalg.norm(b-mean0*a)**2
            U=cf[0,:,None]*a+1j*cf[1,:,None]*b
            for i in range(2,len(cf)):
                a,b=b,2*mv(b)-a
                J=U.imag if i%2 else U.real
                for k in range(1,len(t)):
                    if abs(cf[i,k])>1.e-16:J[k]+=cf[i,k]*b
            P=(abs(U.reshape(len(t),N+1,l))**2).sum(2)
            assert max(abs(P.sum(1)-1))<1e-7
            for i,tm in enumerate(t):
                e=abs(s*(np.vdot(U[i],mv(U[i])).real-mean0));assert e<1e-6
                p=P[i];mean=p@V;sd=np.sqrt(p@((V-mean)**2))
                check=['']*3
                if B==2:
                    F,obs=refs[r]
                    u=(Phi*U[i].reshape(A.shape)[y]).sum(1)
                    check=[mean/obs[i,0]-1,sd/obs[i,1]-1,abs(F[i].conj()@u)**2]
                arow=[B,l,N,r,law,tm,mean,mean/(49*B),sd,p[-10:].sum(),v0,e,*check]
                out.writerow(arow)
            print(B,l,N,r,law,round(arow[7],7),round(v0,5),check,flush=True)
if __name__=='__main__':
    with open('multi.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('B width_count cap r law t V ratio sd edge variance energy_err meanerr sderr fidelity'.split())
        refs={r:exact(K,r,448,'amplitude')[-2:] for r in [.99,.85,1.]}
        for l in [3,5]:
            run(2,1,448,l,w,refs);f.flush()
        for l in [3,5]:
            run(27,6,5400,l,w,None);f.flush()
