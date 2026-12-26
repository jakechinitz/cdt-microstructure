import numpy as np
h=lambda b:np.where((b>0)&(b<1),-b*np.log(np.clip(b,1e-300,1))-(1-b)*np.log(np.clip(1-b,1e-300,1)),0.)
def B(T,X,C,dx=.01):
    n=int(round(X/dx))+1;kmax=int(3*C/dx);ks=np.arange(kmax+1);b=np.clip((ks*dx/(3*C))**3,0,1);hb=h(b);x=np.arange(n)*dx
    F=np.full(n,-np.inf);F[0]=0;ch=[]
    for t in range(T):
        G=np.full(n,-np.inf);c=np.zeros(n,int)
        for k in ks:
            if k>=n: break
            v=F[:n-k]+np.exp(x[:n-k]-X)*hb[k];m=v>G[k:];G[k:][m]=v[m];c[k:][m]=k
        F=G;ch.append(c)
    i=n-1;p=[]
    for c in ch[::-1]: p.append(c[i]);i-=c[i]
    return np.array(p[::-1])*dx/3
for C in (.47,.6):
    for T,X in ((40,10.),(40,25.),(80,40.)):
        H=B(T,X,C);on=np.nonzero(H>.02)[0];m=H[on[0]+2:-2]
        print('C %.2f'%C,'%d ticks, size now e^%d'%(T,X),'| no births until tick',on[0],'| then H = %.3f, spread %.3f'%(m.mean(),np.ptp(m)),'| predicted %.3f'%(C*.3508**(1/3)),'| first and last',np.round(H[on[0]:on[0]+3],2),np.round(H[-3:],2))
