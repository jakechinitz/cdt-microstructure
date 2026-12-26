import numpy as np
from scipy.linalg import expm
n=10;k=np.arange(n);A=np.diag(k[1:]*1.,1);A=A+A.T;s=.4;r=.9;T=5;H=-2*r*np.diag(k*1.)-A;U=expm(-1j*H*s)
W=n*T+1;x=np.zeros((n,W),complex);x[2,0]=.6;x[3,0]=.8j   # start superposition, tag 0
for t in range(T):
    x=U@x;y=np.zeros_like(x)
    for a in range(n): y[a,a:]=x[a,:W-a]
    x=y
pt=(abs(x)**2).sum(1);M=W;pm=np.zeros(n)
for j in range(M):
    l=2*np.pi*j/M;v=np.zeros(n,complex);v[2]=.6;v[3]=.8j;P=np.exp(-1j*l*k)
    for t in range(T): v=P*(U@v)
    pm+=abs(v)**2/M
print('tape against mix: largest difference %.1e'%abs(pt-pm).max(),'| no record differs by %.2f'%(abs(pt-abs(np.linalg.matrix_power(U,T)@np.r_[0,0,.6,.8j,np.zeros(n-4)])**2).sum()/2))
