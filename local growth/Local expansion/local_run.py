"""Classical reduced action on active sites. No supplied scale table."""
from pathlib import Path
import sys, json, time, math
from datetime import datetime
folder=Path(__file__).resolve().parent
retained=folder.parent/'Irregular'/'Retained'
sys.path.insert(0,str(retained))
from geometry import Update,coeff,F,A,B
import numpy as np
from numba import njit,prange
from scipy.ndimage import map_coordinates
from scipy.fft import rfftn,irfftn
K=np.array(json.loads((retained/'Persistence/Records/Local/longer_20261226_134006_062298/coeff.json').read_text())['actual'])
box=3.
axis=np.array([1,-1,0])
omega=2*np.pi/box*np.linalg.norm(np.linalg.solve(F.T,axis))
settings=(14,0,131072)
def write(path,d):
    with path.open('x') as f:json.dump(d,f,indent=1,default=lambda x:x.item(),allow_nan=False)
def dest(tag):
    o=folder/datetime.now().strftime(tag+'_%Y%m%d_%H%M%S_%f');o.mkdir();print(o.name,flush=True);return o
def initial(pos,start):
    x,y,z=(pos*2*np.pi).T
    cloud=(np.sin(x+.16)+.75*np.cos(y-.33)+.55*np.sin(z+.61)+.32*np.cos(x+y-z))/2.62
    h={'mixed':.85+.70*cloud,'rest':0*cloud,'fast':2+cloud*.70,'slow':.30+.25*cloud,'uniform':.85+0*cloud}[start]
    return np.array([np.ones_like(x),1.5*h,np.cos(x-y),omega*np.sin(x-y)])
def grid(n):return np.moveaxis(np.indices((n,)*3),0,-1).reshape(-1,3)/n
def reference(vac,start,T,n=25,sub=100,link=1.):
    # Spatial continuum pseudospectral control. Quarter-time snapshots.
    z=initial(grid(n),start).reshape(4,n,n,n)
    u,v,q,p=z
    f=np.fft.fftfreq(n)*n;mode=np.stack(np.meshgrid(f,f,f[:n//2+1],indexing='ij'))
    symbol=-(2*np.pi/box)**2*np.einsum('axyz,ab,bxyz->xyz',mode,np.linalg.inv(F.T@F),mode)
    def lap(x):return irfftn(symbol*rfftn(x),s=u.shape)
    dt=.25/sub;out=[z.copy()]
    def kick(d):
        r=np.cbrt(u);a=r*r
        v[:]+=d*(.75*vac*u+link*lap(r)/a)
        p[:]+=.5*d*(lap(a*q)+a*lap(q)-q*lap(a))
    for l in range(round(4*T)):
        kick(dt/2)
        for j in range(sub):
            u[:]+=dt*v/2;q[:]+=dt*p/(u*u);u[:]+=dt*v/2
            kick(dt if j+1<sub else dt/2)
        assert u.min()>.5
        out.append(z.copy())
    return np.array(out)
@njit(parallel=True)
def kick(z,r,fac,adj,w,dt,vac,link):
    for i in prange(len(r)):r[i]=np.cbrt(z[0,i])
    for i in prange(len(r)):
        x=r[i];a=x*x;s=0.;f=0.
        for k in range(4):
            j=adj[i,k];b=r[j];l=w[i,k]
            s+=l*(b-x)
            f+=l*(a+b*b)*(z[2,j]-z[2,i])
        z[1,i]+=dt*(.75*vac*z[0,i]+link*fac[i]*s/a)
        z[3,i]+=.5*dt*fac[i]*f
@njit(parallel=True)
def drift(z,dt):
    for i in prange(z.shape[1]):
        x=z[0,i]+.5*dt*z[1,i]
        z[2,i]+=dt*z[3,i]/(x*x)
        z[0,i]+=dt*z[1,i]
@njit(parallel=True)
def poly_step(x,y,out,w,adj,vol,c,first):
    for i in prange(len(vol)):
        for j in range(4):
            s=0.;a=x[j,i]
            for k in range(4):s+=w[i,k]*(x[j,adj[i,k]]-a)
            b=a+s/(160*vol[i])
            if not first:b=2*b-y[j,i]
            y[j,i]=b;out[j,i]+=c*b
def transfer(g,z,op,m,style):
    mask=g.mask.ravel();old=g.anchor;N=g.N
    h=make(op,m)
    owner=old[h.parent]+h.sub*mask[h.parent]
    x=np.ascontiguousarray(z[:,np.r_[owner,owner+N]])
    if style=='copy':return h,x
    ix=h.anchor[(m.ravel()&~mask),None]+np.arange(27)
    t=np.r_[A.sum(1),(B+.25).sum(1)]
    r=(t-t.mean())/t.std()
    a=x[:,ix[:,0]];b=x[:,ix[:,0]+h.N]
    x[:,np.column_stack((ix,ix+h.N))]=.5*((a+b)[:,:,None]+(b-a)[:,:,None]*r)
    out=K[0]*x;y=np.zeros_like(x)
    for j,c in enumerate(K[1:]):
        poly_step(x,y,out,h.w,h.adj,h.vol,c,j==0);x,y=y,x
    return h,out
def make(op,m):
    g=op(m,settings);g.factor=4*(g.n/box)**2/g.vol
    return g
def lap(g,x):
    return sum(g.w[:,j]*(x-x[g.adj[:,j]]) for j in range(4))*g.factor
def interp(field,g):
    return map_coordinates(field,g.pos.T*(len(field)/g.n),order=3,mode='grid-wrap')
def measure(g,z,vac,link,ref=None):
    u,v,q,p=z;r=np.cbrt(u);a=r*r;h=2*v/(3*u);l=np.log(a)
    assert np.isfinite(z).all() and u.min()>.5
    m=g.vol/(2*g.n**3);V=m@(u*u);d=m*u*u/V
    R=8*lap(g,r)/r**5
    rms=lambda x:np.sqrt(d@(x*x))
    sd=lambda x:rms(x-d@x)
    C=R/2+3*h*h-vac
    D=.5*sum(g.w[:,j]*(h-h[g.adj[:,j]])**2 for j in range(4))*g.factor
    E=m@(-4/3*v*v-4*link*r*lap(g,r)+vac*u*u)
    row=dict(sites=len(u),mask=g.mask.mean(),scale=V**(1/3),h=d@h,low=h.min(),high=h.max(),hsd=sd(h),logsd=sd(l),
        curvature=rms(R),constraint=rms(C),momentum=2*np.sqrt(d@(D/a**2)),energy=E,wave_mean=m@p,umin=u.min())
    if ref is not None:
        for name,index in [('wave',2),('size',0),('speed',1)]:
            y=interp(ref[index],g)
            row[name]=rms(z[index]-y)/max(rms(y),1.e-12)
    return row
def evolve(g,z,nstep,vac,link,duration=.25):
    r=np.empty_like(z[0]);dt=duration/nstep
    kick(z,r,g.factor,g.adj,g.w,dt/2,vac,link)
    for j in range(nstep):
        drift(z,dt)
        kick(z,r,g.factor,g.adj,g.w,dt if j+1<nstep else dt/2,vac,link)
def solve(n,seed,vac,T,start='mixed',link=1.,style='live',ref=None,mult=1,trace=False):
    begin=time.perf_counter();op=Update(coeff());m=np.zeros((n,)*3,bool)
    threshold=.34+.69*np.random.default_rng(seed).random(m.shape)
    g=make(op,m);z=initial(g.pos/n,start)
    rows=[];jumps=[];steps=0
    for k in range(round(T*4)+1):
        if k:
            count=max(50,math.ceil(.25*2*n/box*np.sqrt(198)/1.50))*mult
            evolve(g,z,count,vac,link);steps+=count
            assert z[0].min()>.8
        if k and style!='fixed' and not m.all():
            h=np.log(z[0,g.anchor]*z[0,g.anchor+g.N]).reshape(m.shape)/3
            new=m|(h>=threshold)
            if np.any(new!=m):
                before=measure(g,z,vac,link)
                g,z=transfer(g,z,op,new,style);m=new
                after=measure(g,z,vac,link)
                jumps.append(dict(t=k/4,before=before,after=after,dE=after['energy']-before['energy'],
                    dV=(after['scale']/before['scale'])**3-1))
        use=ref is not None and (k in [0,2,3,4,5,6,7,8,round(T*4)] or k%4==0)
        r=measure(g,z,vac,link,ref[k] if use else None);r.update(t=k/4)
        rows.append(r)
        if trace:print(k,*(round(r.get(y,0),5) for y in ['h','hsd','mask','curvature','constraint','wave']),flush=True)
    return dict(n=n,seed=seed,vac=vac,T=T,start=start,link=link,style=style,steps=steps,seconds=time.perf_counter()-begin,rows=rows,jumps=jumps)
def verify():
    op=Update(coeff());n=5;rng=np.random.default_rng(807)
    make(op,np.zeros((n,)*3,bool))
    g=make(op,rng.random((n,)*3)<.25)
    z=initial(g.pos/n,'mixed');z[0]+=rng.normal(0,.02,len(g.vol))
    w=rng.normal(size=len(g.vol));w/=np.sqrt(np.mean(w*w))
    def potential(x):
        a=np.cbrt(x)
        return g.vol@(-3*x*x+4*a*lap(g,a))
    h=1.e-5
    grad=(potential(z[0]+w*h)-potential(z[0]-w*h))/(2*h)
    zv=z.copy();kick(zv,np.empty_like(w),g.factor,g.adj,g.w,1.,3.,1.)
    predict=(-8/3)*((zv[1]-z[1])*g.vol)@w
    var=abs(grad/predict-1)
    evolve(g,zv:=z.copy(),100,3.,1.,.05)
    evolve(g,zv,100,3.,1.,-.05)
    rev=np.max(abs(zv-z))
    a=solve(5,219,3.,1.,'rest')
    homo=abs(a['rows'][-1]['scale']/np.cosh(1.5)**(2/3)-1)
    b=solve(5,219,0.,.5,'rest')
    null=abs(b['rows'][-1]['scale']-1)
    assert var<1.e-6 and rev<1.e-9 and homo<1.e-5 and null<1.e-12
    return dict(variation=var,reverse=rev,uniform=homo,zero=null)
if __name__=='__main__':
    o=dest('pilot')
    check=verify();print(check,flush=True);write(o/'checks.json',check)
    ref=reference(3,'mixed',3,17)
    for n in [9,15]:
        d=solve(n,1281,3,3,ref=ref,trace=True)
        write(o/f'n{n}.json',d)
