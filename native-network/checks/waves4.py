# (e) waves: space phases u fixed, tick factor z unknown. Physical condition = det(K without the 4 single links)/prod|Z_a-1|^2
import numpy as np
from loops import *
rng=np.random.default_rng(4);E,g=metric(1/3);T={k:-v for k,v in table(g).items()};I=[ix[m] for m in SUB if bin(m).count('1')>1]
def cond(Z):return np.linalg.det(K(T,Z)[np.ix_(I,I)])/np.prod(abs(Z-1)**2)
def poly(u,N=64):
    z=np.exp(2j*np.pi*(np.arange(N)+.37)/N);f=np.array([cond(x*u) for x in z]);n=np.arange(-N//2,N//2);c=np.array([np.mean(f*z**(-k)) for k in n]);k=np.where(abs(c)>1e-8*abs(c).max())[0];return n[k],c[k]
ks=E[:,1:]
for size in (.1,.5,1.,2.,3.):
    for _ in range(3):
        k=rng.normal(size=3);k*=size/np.linalg.norm(k);u=np.exp(1j*ks@k);n,c=poly(u);full=np.zeros(n[-1]-n[0]+1,complex);full[n-n[0]]=c;r=np.roots(full[::-1]);r=r[np.argsort(-abs(r))]
        print('k %.1f powers %d..%d  roots |z|:'%(size,n[0],n[-1]),np.round(abs(r),4),' speed/light:',np.round(np.sort(abs(np.angle(r[(abs(abs(r)-1)<1e-3)]))/(size/3)),4))
