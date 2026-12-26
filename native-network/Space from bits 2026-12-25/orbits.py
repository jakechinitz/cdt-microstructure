import numpy as np
from scipy.integrate import quad
# metric -N2 dt^2 + G dr^2 + S r^2 dO^2, a = 2GM/c^2 = 1
def rules():
    q=lambda r:1-1/r
    yield 'A same steps      ',(lambda r:(1-.5/r)**2),(lambda r:1.),(lambda r:1.)
    yield 'B same everywhere ',q,(lambda r:1/q(r)),(lambda r:1/q(r))
    yield 'C equivalence     ',q,(lambda r:1/q(r)),(lambda r:1.)
def bend(N,G,S,r0):
    # bending of light with closest approach r0, u substitution r=r0/sin
    f=lambda r:S(r)*r*r/N(r); b2=f(r0)
    g=lambda x:(lambda r:np.sqrt(G(r)*N(r))/ (S(r)*r*r)*1/np.sqrt(max(1/b2-N(r)/(S(r)*r*r),1e-300))*r0*x*2/(1-x*x)**2)(r0/(1-x*x))
    v=quad(g,0,1,limit=400,epsabs=1e-13,epsrel=1e-11)[0];return 2*v-np.pi
def perihelion(N,G,S,p,e):
    rm,rp=p/(1+e),p/(1-e);A=np.array([[1/N(rm),-1/(S(rm)*rm**2)],[1/N(rp),-1/(S(rp)*rp**2)]]);E2,L2=np.linalg.solve(A,[1,1])
    def g(th):
        u=.5*((1/rm+1/rp)+(1/rm-1/rp)*np.cos(th));r=1/u
        F=(E2/N(r)-1-L2/(S(r)*r*r))/G(r);dr=np.sqrt(max(F,1e-300))
        return np.sqrt(L2)/(S(r)*r*r)/dr*r*r*.5*(1/rm-1/rp)*np.sin(th)
    x,w=np.polynomial.legendre.leggauss(200);th=np.pi*(x+1)/2;v=sum(wi*g(t) for wi,t in zip(w,th))*np.pi/2;return 2*v-2*np.pi
r0=2e4;p=2e4;e=.2056
print('rule | clock slowing /(GM/rc2) | light bending / Einstein | Mercury arcsec per century')
for n,N,G,S in rules():
    print(n,'%.3f'%((1-np.sqrt(N(1e4)))*2e4),'%.3f'%(bend(N,G,S,r0)/(2/r0)),'%.1f'%(42.98*perihelion(N,G,S,p,e)/(3*np.pi/p)))
