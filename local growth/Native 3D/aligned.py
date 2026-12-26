"""Component placements for the finite-angle solver and flat-space balance test."""
import numpy as np
from native import Web, lift, AX, EYE, sym
from diagonal import stationary
from waves import stencil,symbol,pack,BASIS,trace

def shifted(x,adj=False,rule=lift):
    z=rule(x,True) if adj else x.copy()
    for i in AX:
        z[...,i,i]=np.roll(z[...,i,i],-1 if adj else 1,axis=i)
    return z if adj else rule(z)

class Aligned(Web):
    edge_map=staticmethod(shifted)

class Relaxed(Web):
    edge_map=staticmethod(lambda x,adj=False:shifted(x,adj,stationary))

def scan(web):
    k=np.stack(np.meshgrid(*([2*np.pi*np.fft.fftfreq(16)]*3),indexing='ij'),axis=-1).reshape(-1,3)[1:]
    t=stencil(web)
    A=symbol(t,k)
    u,f=stencil(web,True)
    C=np.exp(-1j*k@u.T)@f.reshape(-1,6)
    # map centered components back to stored positions
    P=np.exp(-.5j*(k[:,:,None]+k[:,None,:]))
    P[:,AX,AX]=1
    z=pack(P)
    q=2*np.sin(.5*k)
    S=np.sum(q*q,axis=1)
    G=pack(2*sym(q[:,None,:,None]*EYE[None,:,None,:])).swapaxes(1,2)
    M=np.einsum('mij,lji->ml',BASIS,BASIS)-np.outer(trace(BASIS),trace(BASIS))
    centered=z.conj()[:,:,None]*A*z[:,None,:]
    energy=C*z
    expected=.5*(S[:,None]*trace(BASIS)-np.einsum('mi,aij,mj->ma',q,BASIS,q))
    vals=np.linalg.eigvals(centered)
    ratios=np.sort(abs(vals),axis=1)[:,-2:]/S[:,None]
    problems=abs(np.einsum('mi,mij->mj',C,A)).max(axis=-1)
    errs=[]
    for n in (16,32,64):
        d=np.array([[1,0,0],[1,1,0],[1,-1,1],[1,1,1],[2,1,-3]],float)
        modes=symbol(t,(2*np.pi/n)*d/np.linalg.norm(d,axis=-1)[:,None])
        rates=np.linalg.eigvals(modes)
        ix=np.argsort(abs(rates),axis=1)[:,-2:]
        errs.append(abs(np.sqrt(-np.take_along_axis(rates,ix,axis=1).astype(complex))*n/(2*np.pi)-1).max())
    return dict(count=len(A),growth=np.sqrt(vals.astype(complex)).real.max(),
        gauge=abs(centered@G).max(),momentum=abs(G.swapaxes(1,2)@M@centered).max(),
        extra=abs(np.sort(abs(vals))[:,3]).max(),speed_sq_min=ratios.min(),speed_sq_max=ratios.max(),
        balance_row=abs(energy-expected).max(),closure=problems.max(),dispersion=errs)

if __name__=='__main__':
    for w in (Aligned,Relaxed):print(w.__name__,scan(w))
