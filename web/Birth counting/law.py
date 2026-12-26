import numpy as np,time
from scipy.optimize import minimize,brentq
t0=time.time();C=.5
h=lambda b:-b*np.log(b)-(1-b)*np.log(1-b)
hp=lambda b:np.log((1-b)/b)
print('on paper, B: b = %.4f, H = C b^(1/3) = %.3f per tick at C = %.2f'%(brentq(lambda b:h(b)-3*b*hp(b),.2,.45),C*.351**(1/3),C))
def run(b): x=np.r_[0,np.cumsum(3*C*b[:-1]**(1/3))];return x,np.exp(x)
def solve(T,kind,val,k=0.,seeds=6):
    best=None;rng=np.random.default_rng(0)
    for s in range(seeds):
        z0=rng.normal(-1+.0*s,.5,T)*(1 if s else 0)+[-1.,-3,-6,-.5,-2,-4][s]
        if s==2: z0[-6:]=0
        def split(z): b=1/(1+np.exp(-z));b=np.clip(b,1e-12,1-1e-12);x,N=run(b);H=C*b**(1/3);return b,x,N,H
        def obj(z): b,x,N,H=split(z);return -(N*(h(b)+3*k*(3*H)**2*(1.0264*.5))).sum()/scale
        scale=val if kind=='A' else np.exp(val)
        con=[dict(type='eq',fun=(lambda z:np.log(split(z)[2].sum()/val)) if kind=='A' else (lambda z:split(z)[1][-1]-val))]
        r=minimize(obj,z0,constraints=con,method='SLSQP',bounds=[(-25,8)]*T,options=dict(maxiter=400,ftol=1e-10))
        if abs(con[0]['fun'](r.x))<1e-5 and (best is None or r.fun<best[0]): best=(r.fun,r.x)
    b,x,N,H=split(best[1]);m=H[T//5:-T//5];return b,H,x,-best[0]*scale,(m.max()-m.min())/max(m.mean(),1e-9)
for T,kind,val,nm in ((30,'A',90.,'A  volume 90 in 30 ticks'),(30,'A',3000.,'A  volume 3,000 in 30 ticks'),(30,'B',8.,'B  size now e^8, 30 ticks'),(30,'B',20.,'B  size now e^20, 30 ticks'),(30,'B',30.,'B  size now e^30, 30 ticks')):
    b,H,x,S,sp=solve(T,kind,val);print(nm,'| H over time',np.round(H[::3],2),'last',np.round(H[-4:],2),'| spread in the middle %.2f'%sp,'ways ln %.1f'%S,' %.0fs'%(time.time()-t0),flush=True)
# C: value of one event to the future
for lam in (.3,.6,.69,.70,.8,1.5):
    w=0.;B=[];g=np.r_[1e-12,np.linspace(1e-6,1-1e-6,20001)]
    for t in range(60):
        v=h(g)-lam+np.exp(3*C*g**(1/3))*w;i=v.argmax();w=min(v[i],1e200);B.append(g[i])
    print('C  price %.2f'%lam,'births per event, ticks before the end 0,1,2,5,10,30:',[round(float(B[j]),3) for j in (0,1,2,5,10,30)])
