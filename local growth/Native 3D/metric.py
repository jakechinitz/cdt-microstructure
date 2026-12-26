"""Independent 3D metric-limit control. Unit normal lapse and zero shift.
Only the initial-data constructor uses a scalar elliptic solve."""
import numpy as np
from scipy.fft import fft, ifft, fftn, ifftn, fftfreq
from native import AX,EYE,ext,sym,trace

def dot(spec,*t):
    return np.einsum('...'+spec.replace(',',',...').replace('->','->...'),*t)

def D(f,i,length):
    n=f.shape[i]
    k=(2j*np.pi*fftfreq(n,length/n)).reshape((1,)*i+(n,)+(1,)*(f.ndim-i-1))
    return ifft(fft(f,axis=i)*k,axis=i).real

def seed(n,length,vac,amp,pattern=0,sign=1):
    if n%2!=1 or n<5 or length<=0 or sign not in (-1,1):
        raise ValueError('use an odd periodic grid and a signed branch')
    x,y,z = np.indices((n,)*3)*(2*np.pi/n)
    A=np.zeros(x.shape+(3,3))
    def wave(phase,u,v,a,b):
        A[:] += ext(amp*a*np.cos(phase))*(np.outer(u,u)-np.outer(v,v))
        A[:] += ext(amp*b*np.sin(phase))*(np.outer(u,v)+np.outer(v,u))
    if pattern==0:
        wave(x,EYE[1],EYE[2],1,.45)
        wave(y+.25,EYE[0],EYE[2],.73,-.3)
        wave(z-.3,EYE[0],EYE[1],-.55,.65)
    elif pattern==1:
        for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
            wave((x,y,z)[i]+(x,y,z)[j]+i*.31,(EYE[i]-EYE[j])/np.sqrt(2),EYE[k],1-.2*i,.3+.1*i)
    else:
        raise ValueError('unknown initial pattern')
    square=trace(A@A)
    k=2*np.pi*fftfreq(n,length/n)
    k2=sum(t**2 for t in np.meshgrid(k,k,k,indexing='ij'))
    k2[0,0,0]=np.inf
    psi=np.ones_like(x)
    for _ in range(100):
        mass=np.mean(square*psi**-7)/np.mean(psi**5)
        source=(mass*psi**5-square*psi**-7)/8
        proposal=1-ifftn(fftn(source)/k2).real
        if proposal.min()<=0:
            raise ValueError('nonpositive conformal factor')
        if abs(psi-proposal).max()<2e-14:
            break
        psi=proposal
    else:
        raise ArithmeticError('initial elliptic iteration did not converge')
    H2=(vac+.5*mass)/3
    if H2<0:
        raise ValueError('no real branch')
    g=ext(psi**4)*EYE
    v=2*sign*(np.sqrt(H2)*g+ext(psi**-2)*A)
    return np.stack((g,v))


class Control:
    def __init__(self,length):
        self.length=length

    def geometry(self,g):
        n=g.shape[0]
        if n%2==0 or g.shape!=(n,n,n,3,3) or not np.isfinite(g).all():
            raise ValueError('invalid field')
        np.linalg.cholesky(g)
        inv=np.linalg.inv(g)
        dg=np.stack([D(g,i,self.length) for i in AX],axis=-3)
        gamma=.5*dot('kl,ijl->kij',inv,dg+dg.swapaxes(-3,-2)-np.moveaxis(dg,-3,-1))
        contracted=dot('kki->i',gamma)
        ric=sum(D(gamma[...,i,:,:],i,self.length) for i in AX)
        ric-=np.stack([D(contracted,i,self.length) for i in AX],axis=-2)
        ric+=dot('k,kij->ij',contracted,gamma)-dot('kij,jlk->il',gamma,gamma)
        return inv,gamma,sym(ric)

    def acceleration(self,g,v,vac):
        inv,_,ric=self.geometry(g)
        return sym(2*(vac*g-ric)+v@inv@v-ext(trace(inv@v)/2)*v)

    def step(self,state,vac,dt):
        def f(s):
            return np.stack((s[1],self.acceleration(*s,vac)))
        a=f(state)
        b=f(state+a*dt/2)
        c=f(state+b*dt/2)
        d=f(state+c*dt)
        return state+(a+2*b+2*c+d)*(dt/6)

    def scalar(self,g,v,vac):
        inv,_,ric=self.geometry(g)
        B=inv@v
        return (self.length/len(g))**3*np.sum(np.sqrt(np.linalg.det(g))*(
            (trace(B@B)-trace(B)**2)/8+.5*trace(inv@ric)-vac))

    def readings(self,state,vac,acc=None):
        g,v=state
        K=v/2
        inv,gamma,ric=self.geometry(g)
        B=inv@K
        theta=trace(B)
        scalar=trace(inv@ric)
        C=(scalar+theta**2-trace(B@B))/2-vac
        cov=np.stack([D(K,i,self.length) for i in AX],axis=-3)
        term=dot('lij,lk->ijk',gamma,K)
        cov-=term+term.swapaxes(-1,-2)
        M=dot('ij,ijk->k',inv,cov)-dot('ij,kij->k',inv,cov)
        normM=np.sqrt(np.maximum(0,dot('i,ij,j->',M,inv,M)))
        H=theta/3
        V=np.sqrt(np.linalg.det(g))*(self.length/len(g))**3
        s=B-ext(H)*EYE
        # Orthonormal time, space (double dual), and mixed blocks of Riemann
        frame=np.linalg.inv(np.linalg.cholesky(g))
        def ortho(a):
            return frame@a@frame.swapaxes(-1,-2)
        if acc is None:
            acc=2*(vac*g-ric)+v@inv@v-ext(theta)*v
        t=ortho(K@inv@K-acc/2)+vac/3*EYE
        r=ortho(ric)
        b=ortho(K)
        q=ext(.5*scalar-vac/3)*EYE-r+b@b-ext(theta)*b+ext((theta**2-trace(b@b))/2)*EYE
        curl=cov-cov.swapaxes(-3,-2)
        for a in range(3):
            curl=dot('ai,ijk->jka',frame,curl)
        err2=(trace(t@t)+trace(q@q)+np.sum(curl**2,axis=(-1,-2,-3)))/6
        return dict(volume=V.sum(),mean_rate=np.sum(H*V)/V.sum(),min_rate=H.min(),max_rate=H.max(),
                    max_shear=np.sqrt(np.maximum(0,trace(s@s)).max()),
                    energy=abs(C).max(),momentum=normM.max(),
                    curvature_rms=np.sqrt(np.sum(V*err2)/V.sum()),curvature_peak=np.sqrt(err2.max()),
                    max_spacing=self.length/len(g)*np.sqrt(np.linalg.eigvalsh(g).max()))
