# Two (or more) neighbouring regions of different size. Exact angle sum for a row of planes with cross-size w_j and gaps X_j.
# Every block is flat: base triangle in (time, x) times a square whose side w runs linearly over the triangle. Deterministic.
import numpy as np
from scipy.optimize import fsolve
S_=lambda z:np.sqrt(np.asarray(z,complex))
def tri(l2,w):                         # l2[k] = squared base edge opposite corner k ; returns pieces of the angle sum
    a,b,c=l2;dot=[(b+c-a)/2,(a+c-b)/2,(a+b-c)/2];q=np.asarray(b*c-dot[0]**2,complex);A2=np.where(q.real<0,1j*np.sqrt(np.abs(q)),np.sqrt(np.abs(q)))   # twice the area
    n=[S_(x) for x in l2];th=[]
    for k in range(3):
        i,j=(k+1)%3,(k+2)%3;z=(dot[k]+1j*A2)/(n[i]*n[j]);z=np.where((abs(z.imag)<1e-13)&(z.real<0),z.real+0j,z);th.append(-1j*np.log(z))
    # gradient of w: grad(lam_i).grad(lam_j) = -dot_k/A2^2 (i!=j), l_i^2/A2^2 (i=j)
    g=lambda i,j:(l2[i]/A2**2 if i==j else -dot[3-i-j]/A2**2)
    dw=[sum(w[j]*g(k,j) for j in range(3)) for k in range(3)];gw=sum(w[k]*dw[k] for k in range(3))
    al=[np.pi/2+np.arcsin((A2/n[k])*dw[k]/2/np.sqrt(1+gw/4)) for k in range(3)]          # at base edge k
    be=np.pi/2+np.arcsin(gw/4/(1+gw/4));A=A2/2
    return th,al,A*np.sqrt(1+gw/2)*(2*np.pi-4*be),A/6*(w[0]**2+w[1]**2+w[2]**2+w[0]*w[1]+w[1]*w[2]+w[0]*w[2])
trap=lambda l2,u,v:(u+v)/2*S_(l2+(u-v)**2/4)
def slab(w0,X0,w1,X1,T2,D2,ends=(np.pi,np.pi)):   # T2_j squared upright edge at plane j, D2_j squared diagonal (j,low)->(j+1,high). returns S, V
    r=lambda x:np.roll(x,-1);tot=0;V=0
    # triangle A: (j,low),(j+1,low),(j+1,high) ; triangle B: (j,low),(j+1,high),(j,high)
    thA,alA,sA,vA=tri([r(T2),D2,X0**2],[w0,r(w0),r(w1)]);thB,alB,sB,vB=tri([X1**2,T2,D2],[w0,r(w1),w1])
    tot+=np.sum(sA+sB);V=np.sum(vA+vB)
    lo=thA[0]+thB[0]+np.roll(thA[1],1);hi=np.roll(thA[2],1)+np.roll(thB[1],1)+thB[2]
    tot+=np.sum(w0**2*(ends[0]-lo))+np.sum(w1**2*(ends[1]-hi))
    tot+=np.sum(2*trap(X0**2,w0,r(w0))*(ends[0]-2*alA[2]))+np.sum(2*trap(X1**2,w1,r(w1))*(ends[1]-2*alB[0]))
    tot+=np.sum(2*trap(D2,w0,r(w1))*(2*np.pi-2*alA[1]-2*alB[2]))+np.sum(2*trap(T2,w0,w1)*(2*np.pi-2*np.roll(alA[0],1)-2*alB[1]))
    return tot,V
def one(a,b,T):s=(b-a)/(2*T);return 6*(b*b-a*a)*np.arctan(s)-6*T*(a+b)*np.sqrt(1+2*s*s)*np.arcsin(s*s/(1+s*s))
def exact(x,t,k,e):                    # smooth solution, Lambda=3 (H=1), no lump mass
    w=1+e*np.cos(k*x);p=-e*k*np.sin(k*x);pp=-e*k*k*np.cos(k*x);r=np.sqrt(w*w+p*p)
    return w*np.cosh(t)+r*np.sinh(t),np.cosh(t)+(w+pp)/r*np.sinh(t)
def data(n,L,t,k,e):
    x=np.arange(n)*L/n;g,wt=np.polynomial.legendre.leggauss(12);h=L/n
    return exact(x,t,k,e)[0],np.sum([a*h/2*exact(x+h/2*(1+y),t,k,e)[1] for y,a in zip(g,wt)],0)
def march(n,L,e,tau,steps,Lam=3.):
    k=2*np.pi/L;p=data(n,L,0,k,e);c=data(n,L,tau,k,e);out=[p,c];T2=-tau**2*np.ones(n);h=1e-5
    for s in range(steps):
        (w0,X0),(w1,X1)=out[-2],out[-1]
        Da=-tau**2+X0*X1
        def act(v,nx):
            w,X=v[:n],v[n:];a,Va=slab(w0,X0,w,X,T2,Da);b,Vb=slab(w,X,nx[:n],nx[n:],T2,-tau**2+X1*nx[n:]);return a+b-Lam*(Va+Vb)
        mid=np.r_[w1,X1]
        def eom(nx):
            g=np.zeros(2*n)
            for i in range(2*n):
                u=mid.copy();u[i]+=h;d=mid.copy();d[i]-=h;z=(act(u,nx)-act(d,nx))/(2*h);g[i]=z.imag
            return g/tau
        ln=2*np.log(mid)-np.log(np.r_[w0,X0]);sol,info,ok,msg=fsolve(eom,np.exp(ln),xtol=1e-11,full_output=True)
        if ok!=1 and abs(info['fvec']).max()>1e-6:print('      stopped at step',s,msg[:60],abs(info['fvec']).max());break
        out.append((sol[:n],sol[n:]))
    return out
if __name__=='__main__':
    o=np.ones(1);print('0. all equal, against GPT one-size action:')
    for a,b,T in ((2,2.6,1.8),(5,6,5),(1,1.4,.7)):
        l=T*T+(b-a)**2/4;s,v=slab(a*o,a*o,b*o,b*o,l*o,(l+a*b)*o);print('   ',round(float(s.real),10),round(one(a,b,T),10),' volume',round(float(v.real),6),round(T*(a+b)*(a*a+b*b)/4,6))
    print('1. real time, positive vacuum (rate 1). neighbours start with sizes in ratio %.2f'%(1.3/.7))
    for n,tau,steps in ((2,.05,59),(4,.05,59),(8,.05,59),(16,.025,79)):
        L=6.;o=march(n,L,.3,tau,steps);t=tau*np.arange(len(o));i,j=0,n//2;k=2*np.pi/L
        rate=lambda s,m:np.log(o[s+1][0][m]/o[s][0][m])/tau
        print('  planes',n,' reached time %.2f'%t[-1])
        for tt in (0,1,2,2.9):
            s=int(round(tt/tau))
            if s+1<len(o):
                ex=[np.log(exact(np.array([m*L/n]),t[s+1],k,.3)[0]/exact(np.array([m*L/n]),t[s],k,.3)[0])[0]/tau for m in (i,j)]
                print('     time %.1f  size ratio %.4f (smooth %.4f)  rate difference %+.5f (smooth %+.5f)  mean rate %.4f'%(tt,o[s][0][i]/o[s][0][j],(exact(np.array([0.]),t[s],k,.3)[0]/exact(np.array([j*L/n]),t[s],k,.3)[0])[0],rate(s,i)-rate(s,j),ex[0]-ex[1],(rate(s,i)+rate(s,j))/2))
