import sys,numpy as np
from scipy.optimize import curve_fit
for f in sys.argv[1:]:
    d=np.loadtxt(f,ndmin=2);T=(d.shape[1]-5)//2;d=d[len(d)//2:];ev=d[:,5:5+T];pv=d[:,5+T:]
    # smooth over 2 ticks to remove stutter, centre by circular mean
    out=[];th=2*np.pi*np.arange(T)/T
    for r in pv:
        c=np.angle((r*np.exp(1j*th)).sum());out.append(np.roll(r,T//2-int(round(c/(2*np.pi)*T))))
    a=np.mean(out,0);s=(a+np.roll(a,1))/2;st=np.mean(np.abs(np.diff(np.c_[pv,pv[:,:1]],axis=1)))/pv.mean();alt=np.mean((pv*(-1.)**np.arange(T)).sum(1).__abs__()/pv.sum(1))
    x=np.arange(T)-T/2+.5;res={}
    for nm,g in (('flat',lambda x,A:A+0*x),('gauss',lambda x,A,w,c:A*np.exp(-x**2/2/w**2)+c),('cos3',lambda x,A,w,c:A*np.where(abs(x)<w*np.pi/2,np.cos(np.clip(x/w,-1.57,1.57))**3,0)+c)):
        try: p,_=curve_fit(g,x,s,p0=[s.max()]+([T/8,s.min()] if nm!='flat' else []),maxfev=9000);res[nm]=(np.sqrt(np.mean((g(x,*p)-s)**2))/s.mean(),p)
        except Exception as e: res[nm]=(9,[0,0,0])
    print(f,'samples',len(d),'volume %.0f'%d[:,3].mean(),'pieces/event %.1f'%(d[:,4].mean()/ev.sum(1).mean()),'| miss flat %.2f gauss %.3f cos3 %.3f width %.1f'%(res['flat'][0],res['gauss'][0],res['cos3'][0],abs(res['cos3'][1][1])),'| even-odd %.2f'%alt)
    print('   ',np.round(a).astype(int).tolist())
