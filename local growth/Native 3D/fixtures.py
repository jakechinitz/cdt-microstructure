"""Short flat-vacuum qualification of the aligned finite action, no expansion test."""
import numpy as np
from scipy.signal import resample
from scipy.fft import fft,ifft,fftfreq
from metric import Control,seed
from native import AX,Web
from aligned import Aligned,Relaxed,scan
from collocated import Collocated

def sample(x,n):
    for i in (1,2,3):
        x=resample(x,n,axis=i)
    return x

def shear_offset(s,offset):
    # Translate the smooth fixture or reconstruct for measurement only.
    # Use odd grids so no Nyquist wave requires a choice of sine or cosine.
    n=s.shape[1]
    if not n%2:raise ValueError('odd interpolation grid required')
    p=np.exp(2j*np.pi*fftfreq(n)*offset)
    out=s.copy()
    for i,j in [(0,1),(0,2),(1,2)]:
        x=s[...,i,j]
        for m in (i,j):
            x=ifft(fft(x,axis=m+1)*p.reshape((1,)*(m+1)+(n,)+(1,)*(2-m)),axis=m+1).real
        out[...,i,j]=out[...,j,i]=x
    return out

def exercise(WebType,n,pattern,steps=4):
    length=2*np.pi
    w=WebType(n,length)
    ctl=Control(length)
    data=seed(n+1,length,0,.15,pattern)
    state=sample(data if WebType is Collocated else shear_offset(data,-.5*(n+1)/n),n)
    points=[]
    for t in range(steps+1):
        if t:
            state=w.step(*state,0,.08/steps)
        a=w.readings(*state,0)
        common=sample(state,n+1)
        if WebType is not Collocated:
            common=shear_offset(common,.5*(n+1)/n)
        c=ctl.readings(common,0)
        points.append(dict(t=t*.08/steps,angular=a['balance'],energy=c['energy'],momentum=c['momentum'],
                          total=a['energy'],max_angle=a['max_deficit']))
    return dict(n=n,pattern=pattern,steps=steps,points=points,
                peaks={key:max(p[key] for p in points) for key in ('angular','energy','momentum')}),state

def qualify(check,quick=False):
    from suite import scalar_error
    from waves import hessian
    from native import EYE,sym
    w=Aligned(4,4)
    g=np.broadcast_to(EYE,w.shape+(3,3))
    rng=np.random.default_rng(415)
    def r():return sym(rng.normal(size=g.shape))
    h=r()
    eps=1e-5
    a=(w.acceleration(g+eps*h,0*g,0)-w.acceleration(g-eps*h,0*g,0))/(2*eps)
    e=abs(a-hessian(w,h)).max()
    err=scalar_error(w,g+.013*r(),.08*r(),.017,[r() for _ in range(3)],eps)
    check('aligned','force',max(e,err)<1.e-5,linear=e,nonlinear=err)
    for wtype in (Aligned,Relaxed):
        rec=scan(wtype)
        u,v,z=rec['dispersion']
        ok=(rec['growth']<.001 and rec['extra']<1e-6 and rec['speed_sq_min']>.99
            and max(rec[k] for k in ('gauge','momentum','balance_row','closure'))<1e-8 and
            v<.03 and u>v>z)
        check('aligned',wtype.__name__+'_symbol',ok,**rec)
    if quick:return
    for pattern in (0,1):
        rows=[]
        for n in (8,12,16):
            result,x=exercise(Aligned,n,pattern)
            rows.append(result)
        peaks=[max(a['peaks'].values()) for a in rows]
        check('aligned','finite_3d_'+str(pattern),peaks[2]<peaks[1]<peaks[0] and peaks[2]<.001,
              peak=peaks,details=rows)
def full_alignment(check,quick=False):
    from suite import scalar_error
    from native import EYE,sym,lift
    from aligned import shifted
    from collocated import translate
    w=Collocated(4,4)
    rng=np.random.default_rng(45)
    g=np.broadcast_to(EYE,w.shape+(3,3))
    def r():return sym(rng.normal(size=g.shape))
    h=r()
    err=scalar_error(w,g+.011*h,.08*r(),.017,[r() for _ in range(4)],1e-5)
    a=translate(h,-1)
    inverse=abs(translate(a,1)-h).max()
    eps=1e-5
    def diff(w,x):
        return (w.acceleration(g+eps*x,g*0,0)-w.acceleration(g-eps*x,g*0,0))/(2*eps)
    tangent=abs(diff(w,h)-translate(diff(Aligned(4,4),a),1)).max()
    check('collocated','aligned_action',max(err,tangent,inverse)<1e-5,scalar=err,inverse=inverse,tangent=tangent)
    tet=abs(w.acceleration(g,-2*g,3)-4*g).max()
    initial=g+.008*r()
    v=.07*r()
    x,y=w.step(initial,v,0,.004)
    u,z=w.step(x,-y,0,.004)
    reverse=max(abs(u-initial).max(),abs(v+z).max())
    check('collocated','aligned_reversal',max(reverse,tet)<1e-9,reverse=reverse,analytic=tet)
    if quick:return
    for pattern in (0,1):
        c=Control(2*np.pi)
        ref=seed(25,c.length,0,.15,pattern)
        for _ in range(4):ref=c.step(ref,0,.02)
        rows=[]
        for n in (8,12,16,20,24):
            row,x=exercise(Collocated,n,pattern)
            row['state_error']=abs(x-sample(ref,n)).max()
            row['eligible']=max(row['peaks'].values())<.001
            rows.append(row)
            print('  fixture',pattern,n,row['peaks']['angular'],row['state_error'],flush=True)
            if n==8:
                _,y=exercise(Collocated,n,pattern,8)
                _,z=exercise(Collocated,n,pattern,16)
                dt1=abs(x-y).max()
                dt2=abs(y-z).max()
                check('collocated','aligned_time_'+str(pattern),dt1<1e-5 and dt2<max(dt1/8,1e-10),coarse=dt1,fine=dt2)
        good=all(row['eligible'] for row in rows[-2:])
        converge=all(max(a['peaks'].values())>max(b['peaks'].values()) and a['state_error']>b['state_error'] for a,b in zip(rows,rows[1:]))
        check('collocated','aligned_3d_'+str(pattern),good and converge,details=rows)

if __name__=='__main__':
    for pattern in (0,1):
        for n in (8,12,16):
            z,_=exercise(Aligned,n,pattern)
            print(pattern,n,z['peaks'],flush=True)
