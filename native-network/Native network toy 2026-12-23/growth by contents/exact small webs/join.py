# Empty space, total balance only: size changes (opposite sign) coupled to k pockets of lowest energy E1(t). M = 0.
# size term T(k)(2-2cos): T = 9.91 (N+10k)/100.  equation: T L psi = E1 k psi. Boundary: nothing below k = 0.
import numpy as np
from solve import load,low
R=load('g3x3x3')
import numpy as np
c=39.6353/4
print("t | energy of one pocket | N | balanced state: share of weight with no pocket / within 5 / share beyond 50 pockets")
for t in (.02,.05,.0719,.1,.2,.514,1.4):
    E=low(R,t)[0]
    for N in (128,8192):
        K=400;psi=np.zeros(K);h=c*(N+10*np.arange(K)+5)/100
        psi[0]=1;psi[1]=1  # T(psi0-psi1)=0 at k=0
        for k in range(1,K-1):
            psi[k+1]=(h[k]*psi[k]+h[k-1]*(psi[k]-psi[k-1])-E*k*psi[k])/h[k]
            if abs(psi[k+1])>1e100: psi[:k+2]/=1e100
        # physical solution for E<0 is the decaying one: find with small contents M that closes it
        if E<0:
            from scipy.linalg import eigh_tridiagonal
            d=np.zeros(K);d[:-1]+=h[:-1];d[1:]+=h[:-1];w,v=eigh_tridiagonal(d-E*np.arange(K),-h[:-1],select='i',select_range=(0,0));p=v[:,0]**2;extra=' contents needed %.2f'%w[0]
        else: p=psi**2;p/=p.sum();extra=''
        print("%.4f | %+.3f | %d | %.3f %.3f %.3f%s"%(t,E,N,p[0],p[:6].sum(),p[50:].sum(),extra))
# whole spectrum of one pocket: are there levels above zero even below t_c?
from solve import ham
import scipy.sparse as sp
r=load('g2x2x3');Kk,X,hub,deg,din,A,bad=ham(r)
for t in (.02,.05,.0719,.514):
    w=np.linalg.eigvalsh((sp.diags(t*deg-.26893*X)-t*A).toarray());print('t',t,'levels of the 34-cell list: lowest %.3f, highest %.2f, above zero %d of %d'%(w[0],w[-1],(w>0).sum(),len(w)))
