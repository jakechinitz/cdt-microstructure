import numpy as np
rng=np.random.default_rng(3)
print('TEST 20 held bits: change of the count / v^2')
n=rng.normal(size=(4000000,3));n/=np.linalg.norm(n,axis=1)[:,None]
for v in (.2,.4):
    C=np.array([np.sqrt(1-v*v),1,1]);inst=np.sqrt(((n*C)**2).sum(1)).mean()
    d=rng.normal(size=n.shape);d/=np.linalg.norm(d,axis=1)[:,None]
    a=(n+d*(v*n[:,0]/(1-v*d[:,0]))[:,None])*C;seen=np.sqrt((a*a).sum(1)).mean()
    print('  v %.1f at one instant %.3f, as seen %.3f, needed 1.5'%(v,(inst-1)/v**2,(seen-1)/v**2))
print('TEST 21 one bit per cycle, two-state walk on cells')
for m in (.3,.1,.02):
    out=[]
    for v in (.05,.1,.3,.5,.7,.9):
        lo,hi=0.,np.pi/2
        f=lambda k:np.cos(m)*np.sin(k)/np.sin(np.arccos(np.cos(m)*np.cos(k)))
        for _ in range(200):
            k=(lo+hi)/2;lo,hi=(k,hi) if f(k)<v else (lo,k)
        w=np.arccos(np.cos(m)*np.cos(k));c=(w+k*v)/m;out.append((v,c,(1+v*v)/np.sqrt(1-v*v)))
    print('  m %.2f'%m,' '.join('v %.2f: %.4f (%.4f)'%o for o in out),'| small v coefficient %.3f'%((out[1][1]-1)/.01))
for k in (.05,.3):
    print('  no mass, k %.2f: count / energy = %.4f'%(k,(np.arccos(np.cos(k))+k)/np.arccos(np.cos(k))))
print('TEST 22 pair account in units G m1 m2 / R(mean size): shared bits, motion, total, Newton')
for e in (0.,.3,.6,.9):
    E=np.linspace(0,2*np.pi,200001);r=1-e*np.cos(E);dt=r/(2*np.pi)
    U=np.trapezoid(dt/r,E);T=np.trapezoid(dt*(1/r-.5),E)
    print('  orbit %.1f: %.4f + %.4f = %.4f, Newton %.4f'%(e,-2*U,3*T,-2*U+3*T,T-U))
