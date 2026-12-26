import numpy as np,time
from count import total,wave,d
from room import sh
N=44;a=np.arange(N)-N//2;X=np.stack(np.meshgrid(a,a,a,indexing='ij'),-1)
def P(t):return X[...,0:1]*d[0]+X[...,1:2]*d[1]+X[...,2:3]*d[2]+(t-X.sum(-1))[...,None]*d[3]
def rl(f,j):return f if j==3 else np.roll(f,1,j)
def bk(f,j):return f if j==3 else np.roll(f,-1,j)
def go(m,k,n,w,T):
    n=np.array(n,float);n/=np.linalg.norm(n);om,p,ph,e=wave(max(k,1e-9),n,m);C=total(m);R=P(0);env=np.exp(-(R**2).sum(-1)/(4*w*w)+1j*k*(R@n));A=[env*e[i] for i in range(8)];nrm=np.sqrt(sum((abs(q)**2).sum() for q in A));A=[q/nrm for q in A]
    rows=[];f0=np.zeros((N,)*3);f1=f0.copy();V=[0.,0.];c0=None
    for t in range(T):
        B=[sum(C[i,j]*A[j] for j in range(8)) for i in range(8)];A=[rl(B[i],i%4) for i in range(8)];B2=[sum(C[i,j]*A[j] for j in range(8)) for i in range(8)]
        rho=sum(abs(q)**2 for q in B);th=[];fl=[]
        for j in range(4):
            z=sum(np.conj(B[j+4*c])*bk(B2[j+4*c],j) for c in(0,1));th.append(-np.angle(z));fl.append(sum(abs(B[j+4*c])**2 for c in(0,1)))
        tick=rho*sum(th)/4;own=sum(fl[j]*th[j] for j in range(4));src=(2*tick+own)/3;rows.append((tick.sum(),own.sum(),src.sum()))
        # the packet's own room
        s1=[rl(f1,i) for i in range(4)];g0=[rl(f0,i) for i in range(4)];new=.5*sum(s1)-sum(rl(g0[i],j) for i in range(4) for j in range(i))/6+src/rows[0][0]*3;f0,f1=f1,new;V.append(f1.sum())
        cm=(P(t)*rho[...,None]).sum((0,1,2)) if 0 else None
    r=np.mean(rows,0);V=np.array(V);acc=np.diff(V,2).mean()/3;return om,r[2]/r[0],r[1]/r[0],acc,sum((abs(q)**2).sum() for q in A)
t0=time.time()
for nm,m,k,n in(('light',0,.35,(1,.3,-.5)),('light',0,.35,(-1,-.8,.2)),('light',0,.6,(1,.3,-.5)),('stock at rest',.15,0,(1,.3,-.5)),('stock',.15,.25,(1,.3,-.5)),('stock',.15,.25,(-1,-.8,.2)),('stock',.15,.5,(1,.3,-.5))):
    om,c,own,acc,tot=go(m,k,n,5.5,14);_,p,ph,_=wave(max(k,1e-9),np.array(n)/np.linalg.norm(n),m);v=3*np.linalg.norm(p@d);print('%-14s k %.2f speed/light %.2f | count per energy, read live %.3f, law %.3f (%+.1f%%) | push on volume / push of same energy at rest %.3f | total %.6f'%(nm,k,v,c,1-v*v/3,100*(c/(1-v*v/3)-1),acc,tot),flush=True)
print('%.0fs'%(time.time()-t0))
