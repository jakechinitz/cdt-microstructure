"""Readiness tests only. Each invocation gets an immutable-by-convention result directory."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
from datetime import datetime
import sys, json, hashlib, time, traceback
import numpy as np
from native import Web,AX,EYE,DIRECTIONS,ext,trace,sym,lift,difference,check_ports
from metric import Control,seed
from waves import survey,hessian
from scipy.signal import resample

HERE=Path(__file__).resolve().parent
def files():
    return {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(HERE.glob('*.py'))}

def scalar_error(engine,g,v,vac,dirs,dx):
    # Check the full Euler equation as d/dt (dL/dv) = dL/dg, using the
    # scalar action for both sides, including an independent velocity difference.
    a=engine.acceleration(g,v,vac)
    L=engine.scalar
    def momentum(x,y,u):
        s=1.e-4
        return (L(x,y+s*u,vac)-L(x,y-s*u,vac))/(2*s)
    err=[]
    for u in dirs:
        def derivative(dt):
            return (momentum(g+dt*v,v+dt*a,u)-momentum(g-dt*v,v-dt*a,u))/(2*dt)
        lhs=(4*derivative(.0002)-derivative(.0004))/3
        rhs=(L(g+dx*u,v,vac)-L(g-dx*u,v,vac))/(2*dx)
        err.append(abs(lhs-rhs)/max(1,abs(lhs),abs(rhs)))
    return max(err)

def wiring(check):
    rng=np.random.default_rng(8)
    for n in (4,8,12):
        w=Web(n,1.)
        a,c=w.ports()
        single=np.sort(w.cells[:,np.array([(i,j) for i in range(4) for j in range(i+1,4)])],axis=-1)
        ix=np.argsort(w.ids.ravel())
        eq=np.diff(w.ids.ravel()[ix])==0
        consistent=np.all(np.diff(single.reshape(-1,2)[ix],axis=0)[eq]==0)
        pairs=np.unique(single.reshape(-1,2),axis=0)
        check('geometry',f'ports_{n}',consistent and len(pairs)==7*n**3 and len(a)==6*n**3,
              cells=len(a),unique_edges=len(pairs))
    a[0,0]=a[0,1]
    try:
        check_ports(a,c)
    except ValueError:
        check('geometry','bad_port_refused',True)
    else:
        check('geometry','bad_port_refused',False)
    w=Web(4,1)
    g=np.broadcast_to(EYE-.25,w.shape+(3,3)).copy()
    flat=w.readings(g,g*0,0)
    check('geometry','oblique',flat['max_deficit']<1e-10 and abs(flat['tet_volume']-.5)<1e-11,**flat)
    try:
        w.angles(-g)
    except ValueError:
        check('geometry','negative_edge_refused',True)
    else:
        check('geometry','negative_edge_refused',False)
    x=rng.normal(size=w.shape+(3,))
    h=2*sym(np.stack([difference(x,i,False) for i in AX],axis=-1))
    exact=np.stack([2*((x-np.roll(x,tuple(d),axis=AX))@d) for d in DIRECTIONS],axis=-1)
    err=abs(lift(h)-exact).max()
    f=rng.normal(size=exact.shape)
    adj=abs((lift(h)*f).sum()-(lift(f,True)*h).sum())
    check('geometry','coordinate_and_transpose',max(err,adj)<1e-10,coordinate=err,adjoint=adj)

def native_checks(check):
    rng=np.random.default_rng(333)
    w=Web(4,4)
    g=np.broadcast_to(EYE,w.shape+(3,3)).copy()
    def r():return sym(rng.normal(size=g.shape))
    u=g+.013*r()
    v=.08*r()
    e=scalar_error(w,u,v,.017,[r() for _ in range(4)],1e-5)
    check('finite','action',e<1.e-5,error=e)
    a,b=w.step(u,v,.017,.004)
    x,y=w.step(a,-b,.017,.004)
    e=max(abs(x-u).max(),abs(y+v).max())
    check('finite','reverse',e<1.e-9,error=e)
    for sign in (0,1,-1):
        rate=.7*sign
        e=abs(w.acceleration(g,2*rate*g,3*rate**2)-4*rate**2*g).max()
        check('finite','analytic_'+str(sign),e<1e-10,error=e)
    h=r()
    eps=1e-5
    fixed=(w.acceleration(g+eps*h,0*g,0)-w.acceleration(g-eps*h,0*g,0))/(2*eps)
    err=abs(fixed-hessian(w,h)).max()
    check('finite','independent_linearization',err<1e-5,error=err)
    z=survey()
    check('finite','flat_wave_speeds',z['max32']<.03 and z['improving'] and z['gauge_error']<1e-9,
          error=z['max32'],gauge=z['gauge_error'],rows=z.pop('dispersion'))
    check('finite','flat_spectrum',z['growth']<.001,**z)
    # Constrained tangent at a time-symmetric flat slice, lattice period two.
    pol=ext((-1.)**np.indices(w.shape)[1:].sum(axis=0))
    u=pol*np.array([[1.,0,0],[0,.5,-.5],[0,-.5,.5]])
    def response(h,epsilon):
        def signed(x):
            ell,d,_=w.angles(x)
            R=(ell*d).sum(axis=-1)/2
            for i,m in enumerate(DIRECTIONS):
                R+=np.roll(ell[...,i]*d[...,i],tuple(-m),axis=AX)/2
            return (R*pol[...,0,0]).mean()
        return (signed(g+epsilon*h)-signed(g-epsilon*h))/(2*epsilon)
    a=hessian(w,u)
    direct=(w.acceleration(g+eps*u,g*0,0)-w.acceleration(g-eps*u,g*0,0))/(2*eps)
    start=response(u,eps)
    later=response(direct,eps)
    check('finite','linear_balance_closure',abs(start)<1e-7 and abs(later)<1e-6,
          start=start,second_time_derivative=later,analytic_acceleration=a[0,0,0],direct_error=abs(a-direct).max())
    # Compare principal response for smooth shear with both engines, no long evolution.
    errors=[]
    for n in (8,16,32):
        grid=Web(n,2*np.pi)
        h=ext(np.cos(np.indices(grid.shape)[0]*2*np.pi/n))*np.diag([0.,1.,-1.])
        errors.append(np.linalg.norm(hessian(grid,h)/grid.dx**2+h)/np.linalg.norm(h))
    check('finite','long_wave_tensor',errors[2]<errors[1]<errors[0] and errors[2]<.03,errors=errors)

def metric_checks(check):
    c=Control(2*np.pi)
    g=np.broadcast_to(EYE,(7,7,7,3,3)).copy()
    for sign in (0.,-.5,1.):
        a=c.acceleration(g,2*sign*g,3*sign**2)
        z=c.readings((g,2*sign*g),3*sign**2,a)
        err=max(abs(a-4*sign**2*g).max(),z['curvature_peak'],z['momentum'],z['energy'])
        check('control',f'analytic_{sign}',err<1e-11,error=err)
    for typ,b in enumerate((np.diag([0.,1.,-1.]),np.array([[0.,0,0],[0,0,1],[0,1,0]]))):
        h=ext(np.cos(np.indices(g.shape[:3])[0]*2*np.pi/7))*b
        eps=1e-5
        err=abs((c.acceleration(g+eps*h,0*g,0)-c.acceleration(g-eps*h,0*g,0))/(2*eps)+h).max()
        check('control',f'polarization_{typ}',err<1.e-7,error=err)
    # Curved periodic geometry and independent variations, analytic TT initial data.
    z=seed(11,c.length,0,.15)
    for _ in range(2):z=c.step(z,0,.02)
    rng=np.random.default_rng(120)
    coords=np.indices(z.shape[1:4])*(2*np.pi/11)
    dirs=[sym(rng.normal(size=(3,3)))+ext(np.cos(coords[i]))*sym(rng.normal(size=(3,3))) for i in AX]
    e=scalar_error(c,*z,0,dirs,1.e-5)
    check('control','scalar_variation',e<1.e-5,error=e)
    reverse=z.copy()
    reverse[1]*=-1
    reverse=c.step(c.step(reverse,0,.02),0,.02)
    reverse[1]*=-1
    err=abs(reverse-seed(11,c.length,0,.15)).max()
    check('control','reversal',err<1e-8,error=err)
    z[1,0,0,0,0,0]+=.2
    bad=c.readings(z,0)
    check('control','damaged_rate_detected',bad['momentum']>.001,**bad)

def short(check):
    c=Control(2*np.pi)
    for pattern in (0,1):
        def evolve(n,steps):
            z=seed(n,c.length,0,.15,pattern)
            init=c.readings(z,0)
            peak=max(init['energy'],init['momentum'])
            for _ in range(steps):
                z=c.step(z,0,.08/steps)
                last=c.readings(z,0)
                peak=max(peak,last['energy'],last['momentum'])
            return z,dict(n=n,dt=.08/steps,initial=init,final=last,peak=peak)
        rows=[]
        states=[]
        for n in (7,11,15):
            z,row=evolve(n,4)
            rows.append(row)
            states.append(z)
        def interp(x):
            for i in (1,2,3):x=resample(x,15,axis=i)
            return x
        errs=[abs(interp(x)-states[-1]).max() for x in states[:-1]]
        peaks=[r['peak'] for r in rows]
        check('control','convergence_'+str(pattern),peaks[-1]<.001 and
              peaks[-1]<max(peaks[1],1e-10) and peaks[1]<peaks[0] and errs[1]<errs[0],
              sampled_state_errors=errs,peaks=peaks,details=rows)
        half,_=evolve(11,8)
        quarter,_=evolve(11,16)
        a=abs(half-states[1]).max()
        b=abs(quarter-half).max()
        check('control','time_'+str(pattern),b<max(a/8,1.e-10) and a<1e-5,coarse=a,fine=b)

def main():
    from fixtures import qualify,full_alignment
    import argparse
    parser=argparse.ArgumentParser(description='Qualification only. No production evolution.')
    parser.add_argument('--quick',action='store_true',help='algebra and regression checks only')
    quick=parser.parse_args().quick
    start=time.perf_counter()
    out=HERE/'checks'/datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    out.mkdir(parents=True)
    import scipy
    report=dict(build=files(),python=sys.version,numpy=np.__version__,scipy=scipy.__version__,tests=[])
    def check(group,name,ok,**data):
        report['tests'].append(dict(group=group,test=name,ok=bool(ok),**data))
        print('PASS' if ok else 'HOLD',name,flush=True)
    report['scope']='quick' if quick else 'full suite'
    for f in (wiring,native_checks,metric_checks,*(() if quick else (short,)),qualify,full_alignment):
        try:
            if f in (qualify,full_alignment):f(check,quick)
            else:f(check)
        except Exception:
            check('suite',f.__name__,False,exception=traceback.format_exc())
            traceback.print_exc()
    report['seconds']=time.perf_counter()-start
    report['held']=[r['test'] for r in report['tests'] if not r['ok']]
    report['known_comparators']=['flat_spectrum','linear_balance_closure','finite_3d_1']
    report['unexpected']=[r for r in report['held'] if r not in report['known_comparators']]
    report['production']='BLOCKED'
    report['admission']='OPEN - no fully 3D physical birth law'
    if files()!=report['build']:
        report['held'].append('source changed during test')
        report['unexpected'].append('source changed during test')
    def convert(x):
        if isinstance(x,np.ndarray):return x.tolist()
        return x.item()
    with (out/'report.json').open('x',encoding='utf8') as f:
        json.dump(report,f,indent=2,default=convert,allow_nan=False)
    print(out,report['seconds'],report['held'],'production',report['production'])
    return 1 if report['unexpected'] else 0

if __name__=='__main__':
    sys.exit(main())
