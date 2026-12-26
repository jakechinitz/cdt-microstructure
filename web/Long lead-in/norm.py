import numpy as np
from scipy.linalg import polar
from scipy.special import jv
# births only on a ring of M sizes, times forgotten: step = sum_b g^b/b! S^b ; nearest norm-keeping step
M=256;p=2*np.pi*np.fft.fftfreq(M)
print('births only, nearest norm-keeping step: chance of each change of size in one tick')
for g in (.1,.3,1.):
    f=np.exp(g*np.exp(1j*p));u=f/abs(f);c=np.fft.fft(u)/M;P=abs(c)**2
    print('  g %.1f: total before %.3f to %.3f (must be 1) | after: -2 %.4f  -1 %.4f  0 %.4f  +1 %.4f  +2 %.4f | removal against births %.2f'%(g,(abs(f)**2).min(),(abs(f)**2).max(),P[-2%M],P[-1%M],P[0],P[1],P[2],P[M//2:].sum()/P[1:M//2].sum()))
# search: can any births-only amplitudes keep the total?
rng=np.random.default_rng(0);best=[]
from scipy.optimize import minimize
for t in range(30):
    z=rng.normal(size=10);h=lambda z:((abs(sum((z[2*b]+1j*z[2*b+1])*np.exp(1j*b*p) for b in range(5)))**2-1)**2).mean()
    r=minimize(h,z,method='BFGS');a=abs(r.x[::2]+1j*r.x[1::2]);best.append((r.fun,np.sort(a)[::-1][:2]))
ok=[b for b in best if b[0]<1e-8];print('search with up to 4 births a tick: %d of 30 reach a kept total; second largest amplitude in them at most %.4f'%(len(ok),max(b[1][1] for b in ok)))
