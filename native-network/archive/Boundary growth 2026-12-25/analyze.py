import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,csv
from pathlib import Path
from scipy.optimize import minimize_scalar,least_squares
from scipy.ndimage import label
def summarize(y):
    q=y.astype(float)-1;T=q.shape[1];s=q.sum(1)
    cm=q@np.exp(2j*np.pi*np.arange(T)/T)/s
    phase=np.angle(cm)*T/(2*np.pi)
    x=np.arange(T)-T//2
    i=phase[:,None]+x
    f=np.floor(i).astype(int);d=i-f
    Al=np.arange(len(y))[:,None]
    a=q[Al,f%T]*(1-d)+q[Al,(f+1)%T]*d
    above=a>a.max(1)[:,None]*.1
    mask=label(above,np.array([[0,0,0],[1,1,1],[0,0,0]]))[0]
    key=mask[np.arange(len(y)),a.argmax(1)]
    dom=(a*(mask==key[:,None])).sum(1)/s
    return a,np.column_stack((s**2/(q*q).sum(1),q.max(1),np.abs(cm),dom))
def score(p):
    t=np.arange(len(p))-len(p)//2
    def model(w,n):
        x=np.abs(t)/w
        z=np.exp(-.5*x*x) if n<0 else np.cos(np.minimum(np.pi*.5,x))**n
        return z*p.sum()/z.sum()
    def residual(w,n):return (model(w,n)-p)/np.linalg.norm(p)
    def fit(n):
        r=minimize_scalar(lambda w:np.linalg.norm(residual(w,n)),bounds=(1,len(t)*2),method='bounded')
        return r.x,r.fun
    c,e=fit(3);b,g=fit(-1)
    r=least_squares(lambda z:residual(*z),(c,3.),bounds=((.5,.25),(len(t)*3,20)))
    return c,e,g,r.x[1],model(c,3),model(b,-1)
def rhat(x):
    m,n=x.shape
    x=x.reshape(2*m,n//2)
    w=x.var(axis=1,ddof=1).mean()
    return np.sqrt((n/2-1)/(n/2)+x.mean(1).var(ddof=1)/w)
def collect(folder,name):
    dest=Path(name);dest.mkdir(exist_ok=True)
    root=Path(folder)
    fields='model L T total n width height moment dominant w_rhat h_rhat energy_rhat w_start_range h_start_range cos_scale cos_error gaussian_error exponent centre_sd rms_relative'.split()
    rows=[]
    for file in sorted(root.glob('*_0.npz')):
        prefix=file.stem[:-1];files=list(root.glob(prefix+'*.npz'))
        if len(files)!=3:continue
        model,L,T,_=file.stem.split('_')
        data=[np.load(f) for f in sorted(files)]
        y=np.vstack([d['paths'] for d in data])
        a,obs=summarize(y);p=a.mean(0)
        w,h,m,d=obs.mean(0);c,e,g,n,cos,gauss=score(p)
        ww=obs[:,0].reshape(3,-1);hh=obs[:,1].reshape(3,-1)
        rE=rhat(np.array([z['energy'] for z in data]))
        delta=lambda v:np.ptp(v.mean(1))/v.mean()
        sd=a.std(0)
        row=[model,int(L),int(T),int(y[0].sum()),len(y),w,p.max(),m,d,rhat(ww),rhat(hh),rE,delta(ww),delta(hh),c,e,g,n,sd[len(sd)//2],np.linalg.norm(sd)/np.linalg.norm(p)]
        rows.append(row)
        np.savez_compressed(dest/(prefix+'stats.npz'),mean=p,cos=cos,gauss=gauss,sd=sd,obs=obs,cov=np.cov(a.T),profiles=a[::30])
        for z in data:z.close()
    rows.sort(key=lambda r:(r[0],r[2]/r[1],r[1]))
    with open(dest/'summary.csv','w',newline='') as f:
        wr=csv.writer(f);wr.writerow(fields);wr.writerows(rows)
    for model in sorted(set(row[0] for row in rows)):
        for fac in (6,8):
            mat=np.array([r[1:] for r in rows if r[0]==model and r[1]*fac==r[2]])
            if len(mat)<2:continue
            print(model,fac,'n',len(mat),'slopes W H sigma rel',np.round(np.polyfit(np.log(mat[:,2]),np.log(mat[:,[4,5,17,18]]),1)[0],4))
            print('L, W, height, dipole, dom, maxR, cos, Gauss, power')
            for r in mat:print('%2d %5.2f %7d %.3f %.3f %.4f %.4f %.4f %.2f'%(r[0],r[4],r[5],r[6],r[7],max(r[8:11]),r[14],r[15],r[16]))
if __name__=='__main__':
    import sys
    collect(*sys.argv[1:])
