"""Can the flat linear failure be removed by kinetic quadrature alone?"""
import numpy as np
from itertools import permutations
from native import AX,EYE,PAIRS,DIRECTIONS,trace,lift,ext,Web
from waves import BASIS,stencil,symbol,sym

def mass(k):
    # Evaluate the length-response stencil from an impulse.
    n=8
    r=np.rint(n*np.fft.fftfreq(n)).astype(int)
    xyz=np.stack(np.meshgrid(r,r,r,indexing='ij'),-1)
    response=[]
    for b in BASIS:
        y=np.zeros((n,n,n,3,3))
        y[0,0,0]=b
        response.append(lift(y))
    R=np.stack(response,-1)
    keep=np.max(abs(R),axis=(-1,-2))>1e-12
    Y=(np.exp(-1j*k@xyz[keep].T)@R[keep].reshape(-1,42)).reshape(-1,7,6)
    out=np.zeros((len(k),6,6),complex)
    for order in permutations(AX):
        m=np.r_[0,np.cumsum(1<<np.array(order))]
        x=DIRECTIONS[m[1:]-1]
        H=np.linalg.inv(x@x.T)
        q=np.stack([Y[:,(m[i]^m[j])-1,:]*np.exp(1j*k@x[j-1])[:,None] for i,j in PAIRS],axis=-1)
        u,v,z,p,r,s=np.moveaxis(q,-1,0)
        a,b,c=(u+v-p)/2,(u+z-r)/2,(v+z-s)/2
        delta=np.stack((u,a,b,a,v,c,b,c,z),-1).reshape(-1,6,3,3)
        B=H@delta
        out+=(np.einsum('nmij,nlji->nml',B.conj(),B)-np.einsum('nm,nl->nml',trace(B).conj(),trace(B)))/6
    return out

def check():
    k=np.stack(np.meshgrid(*([2*np.pi*np.fft.fftfreq(16)]*3),indexing='ij'),axis=-1).reshape(-1,3)
    A=symbol(stencil(),k)
    M0=np.einsum('mij,lji->ml',BASIS,BASIS)-np.outer(trace(BASIS),trace(BASIS))
    M=mass(k)
    S=M0@A
    valid=abs(np.linalg.eigvalsh(M)).min(axis=1)>1e-9
    target=np.argmin(np.linalg.norm(k/np.pi+[0,1,1],axis=-1))
    print('mass, spatial errors',abs(M[0]-M0).max(),abs(S-S.conj().swapaxes(1,2)).max())
    print('sampled',len(k),'singular',sum(~valid))
    print('target mass eigenvalues',np.linalg.eigvalsh(M[target]))
    if valid[target]:
        F=np.linalg.solve(M[target],S[target])
        print('target squared growth rates',np.linalg.eigvals(F))
        print('balance acceleration',np.array([4,0,0,-2,4,-2])@F@np.array([1,0,0,.5,-.5,.5]))
    vals=np.linalg.eigvals(np.linalg.solve(M[valid],S[valid]))
    rates=np.sqrt(vals).real
    i,j=np.unravel_index(np.argmax(rates),rates.shape)
    print('peak exponent',rates[i,j],'k/pi',k[valid][i]/np.pi,'over threshold',sum(rates.max(axis=1)>.001))
if __name__=='__main__':check()
