import sys,numpy as np,time,collections
from edge import *
from sym import classes
from path import Fast
n,TM,secs=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]);seed=int(sys.argv[4])
p=Problem('low',n,TM,[(0,0,0,8)]);cl,c=classes(p,n);s=Fast(p,cl,c);D=1/np.sqrt(s.n)
x0,f=p.feasible(p.sp[p.fi]);y0=np.bincount(cl,x0)/s.n
def lm(y,it=400,floor=1e-6):
    mu=1e-2;S,g,H=s.all(y);g=g*D;N=np.linalg.norm(g)
    for q in range(it):
        w,Q=np.linalg.eigh(H*D[:,None]*D[None]);cc=Q.T@g;good=False
        for tr in range(18):
            z=y-(Q@(w/(w*w+mu)*cc))*D
            if s.shape(z)>floor:
                S2,g2,H2=s.all(z);M=np.linalg.norm(g2*D)
                if M<N: good=True;break
            mu=max(mu*4,1e-13)
        if not good: break
        y=z;H=H2;rate=N/M;g=g2*D;N=M;mu*=.15
        if N<1e-11: break
    return y,N,w,q
rng=np.random.default_rng(seed);t0=time.time();res=[];k=0
while time.time()-t0<secs:
    a=[0,.1,.2,.4,.8][k%5];y=None
    for tr in range(12):
        z=y0+rng.normal(size=c)*a
        if a>.15: # repair to a real shape
            z=np.bincount(cl,p.feasible(z[cl],m=rng.uniform(.005,.12))[0])/s.n
        if s.shape(z)>1e-4: y=z;break
        a*=.7
    k+=1
    if y is None: continue
    y,N,w,q=lm(y);res.append((N,s.shape(y),y.max(),q))
    if N<1e-9:
        T=p.total(y[cl]);m=p.mins(y[cl]);print('FOUND seed',seed,'start',k,'force %.1e sum %.6f ln W %.5f / %.5f shape %.4f real-time bad %d signs + %d - %d reach %.2f'%(N,T[0],.04593*T[0],.0768*T[0],m[0],m[4],(w>0).sum(),(w<0).sum(),y.max()),flush=True)
        np.savez('found_%d_%d_%d.npz'%(n,seed,k),y=y,cl=cl)
r=np.array(res);o=np.argsort(r[:,0]);print('seed',seed,'starts',len(r),'solutions',(r[:,0]<1e-9).sum(),'| smallest leftover forces',np.round(r[o[:6],0],4),'their smallest shape',np.round(r[o[:6],1],5),'ended on a flat piece',(r[:,1]<1e-4).mean().round(2),'reach',np.round(r[o[:6],2],1))
