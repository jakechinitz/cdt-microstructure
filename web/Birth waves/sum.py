import numpy as np,time
from scipy.special import gammaln
t0=time.time();k=.0459;dL=1.4548
def setup(n0,n1,H,eps,count):
    lam=3*k*H*H;n=np.arange(n0,n1+1);L=n*dL;M=len(n);A=np.zeros((M,M),complex)
    for i in range(M):
        for j in range(i,M):
            B=j-i;Lm=(L[i]+L[j])/2;S=-3*k*Lm*(B*dL)**2/eps-lam*Lm**3*eps
            c=0.
            if count: m=n[i]**3*eps*3;c=gammaln(m+1)-gammaln(B+1)-gammaln(m-B+1)      # places and ticks inside the block
            A[i,j]=np.exp(1j*S+c-(np.log(float(n[i]))*3+np.log(3*eps))*B)               # divide out the common n^3 per birth
    return A
def durations(n0,n1,H,eps,count,TB):
    A=setup(n0,n1,H,eps,count);v=np.zeros(A.shape[0],complex);v[0]=1;amp=[]
    for t in range(TB): v=v@A;amp.append(v[-1])
    return np.array(amp),A
def survive(amp,eps,w):
    T=np.arange(1,len(amp)+1)*eps;c=np.linspace(T[0],T[-1],400);return c,np.array([abs((amp*np.exp(-.5*((T-x)/w)**2)).sum()) for x in c])
if __name__=='__main__':
    n0,n1,eps=20,60,12.
    for count in (False,True):
        for H in (.004,.006,.009):
            Tm=int(3*np.log(n1/n0)/H/eps);amp,A=durations(n0,n1,H,eps,count,Tm);Ts=np.log(n1/n0)/H;w=max(2*eps,.12*Ts);c,s=survive(amp,eps,w);p=c[s.argmax()]
            far=s[(abs(c-Ts)>.5*Ts)].max()/s.max()
            print('counting','on ' if count else 'off','H %.3f'%H,'Einstein duration %.0f'%Ts,'| surviving duration %.0f'%p,'miss %.0f%%'%(100*(p/Ts-1)),'| largest far away %.2f of the peak'%far,'| total phase %.0f'%(k*H*((n1*dL)**3-(n0*dL)**3)),' %.0fs'%(time.time()-t0),flush=True)
