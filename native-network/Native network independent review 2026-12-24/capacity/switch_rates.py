"""Fixed 20 total cells, two prepared identical spheres vs one. No growth-rate input.
Two elementary Hamiltonians with identical off-diagonal entries. Finite illustration only.
"""
from same_switch import *
from beginning_audit import start,ids
import numpy as np
import scipy.linalg as la
from fractions import Fraction as Q
def rates():
    n=20
    D=np.zeros((n,n),np.int64);D[0,1]=1200;D[1,0]=1
    a=np.array([28800]+[autos[g] for g in list(M)])
    bend=np.zeros(n);bend[0]=20
    for c,s in M.items():
        bend[ix[c]]=sum(point(web(s))[1].values())/2
        for _,d in swaps[c]:D[ix[c],ix[d]]+=1
    assert np.array_equal(D*a[None,:],D.T*a[:,None])
    assert bend[1]==14
    A=np.sqrt(D*D.T)
    print('raw out and orbit-normalized amplitudes',D[:2,:4],A[:2,:4])
    print('degree',D.sum(1))
    # rigorous bound for the pure (bend off) difference model via moments
    # spectrum of block excluding seed bounded by maximum absolute row sum in scalar basis
    R=int(np.max(np.sum(D[1:,:],axis=1)+np.sum(D[1:,1:],axis=1)))
    u=Q(1200,(1200-R)**2)
    print('R',R,'uniform in time difference model probability upper',float(4*u/(1+u)**2))
    for b in (0,.26893):
        for diag in [True,False]:
            H=.514*(diag*np.diag(D.sum(1))-A)-b*np.diag(bend)
            w,U=la.eigh(H)
            x=U[0]**2
            p=1-abs(np.exp(-.05j*w)@x)**2
            V=la.expm(-.05j*H)
            assert abs(p-np.linalg.norm(V[1:,0])**2)<1e-11
            print('beta,degree diagonal',b,diag,'join probability at 0.05',p,'unitarity residual',np.linalg.norm(V@V.conj().T-np.eye(n)))
    for r in (Q(1,5),Q(1,1),Q(2,1)):
        # reversible on an enlarged input, same switch after preparation
        print('example reduced matrix ratio',r,'fixed swap, h for preformed donor projected in two-component example',float(r)*.514*np.sqrt(30))
if __name__=='__main__':rates()
