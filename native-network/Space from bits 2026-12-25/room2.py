import numpy as np
from room import sh,pos,d
def go(T,q=3.):
    f0=np.zeros((T+1,)*3);f1=f0.copy();pt=[0]*4
    for t in range(T):
        s1=[sh(f1,i) for i in range(4)];g0=[sh(f0,i) for i in range(4)];new=.5*sum(s1)-sum(sh(g0[i],j) for i in range(4) for j in range(i))/6
        i=t%4;pt[i]+=1;new[pt[0],pt[1],pt[2]]+=q;f0,f1=f1,new
    X,m=pos(T,T);c=X[pt[0],pt[1],pt[2]];r=np.sqrt(((X-c)**2).sum(-1));return f1,X-c,r,m
P=[]
for T in(24,48,96,140):
    f,X,r,m=go(T);a=abs(f);tot=a[m].sum();o=[a[m&(r>T/3+k)].sum()/tot for k in(0,2)];o.append(a[m&(r>1.1*T/3)].sum()/tot);print('ticks %d: room outside light\'s reach %.3f, beyond 2 steps more %.3f, beyond 10%% more %.3f; below zero anywhere %.1e'%(T,*o,f[m].min()/f.max()),flush=True);P.append((T,o[2]))
v=X/np.maximum(r,1e-9)[...,None]
for lo,hi in((6,8),(12,15),(20,24),(28,32)):
    z=m&(r>=lo)&(r<hi);w=f[z]*r[z];l=w[(v[z]@d.T).max(1)>.95].mean();k=w[(v[z]@-d.T).max(1)>.95].mean();print('%d-%d steps: mean %.3f, spread between directions +-%.1f%%, spread x distance %.2f'%(lo,hi,w.mean(),100*(l-k)/2/w.mean(),(l-k)/2/w.mean()*(lo+hi)/2))
