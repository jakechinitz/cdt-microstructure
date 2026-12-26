"""No taper. Let the old nonuniform solution evolve. Duplicate the seam,
then enforce energy balance on each new plane. Compare the same old clocks."""
from strips import *
def prepare(n,method,atflat=False):
    mask=np.load(here/f'band{n}.npy')
    dx=4/n
    l=(~mask).sum()
    x=2*np.pi*(np.arange(l)+.5)/l
    z=np.zeros((8,l))
    z[5]=1.35*np.cos(2*x)
    z[4]=1;z[3]=1+.5*z[5]**2
    y=z if atflat else evolve(z,0,.25,dx,method,.44)
    assert max(abs(y[:6,0]-y[:6,-1]))<1.e-8
    # reflection symmetry around cut and fourth-order reading of centered data
    edge=(9*y[:,0]-y[:,1])/8
    if atflat:
        edge=np.array([0.,0.,0.,1+1.35**2/2,1.,1.35,0.,0.])
    joint=np.empty((8,n));joint[:,~mask]=y
    joint[:,mask]=edge[:,None];joint[6:,mask]=0.
    u,w=edge[4:6]
    joint[3,mask]=(3-u*u+w*w)/(2*u)
    assert np.array_equal(joint[:,~mask],y)
    return joint,y,mask,dx
def curvature(y,dx):
    from layers import rhs
    X,s,P,k,u,w,v,r=y
    d=rhs(y,dx,3.)
    Du,Dw,Dv,Dr=derivative(y[4:],dx)*np.exp(-X)
    b,c=u+w,u-w
    return np.array([d[3]+k*k-1,d[4]+d[5]+b*b-1,d[4]-d[5]+c*c-1,
                     k*b-Dv-Dr-(v+r)**2-1,k*c-Dv+Dr-(v-r)**2-1,b*c-v*v+r*r-1,
                     np.sqrt(2)*(Du+Dw+(b-k)*(v+r)),np.sqrt(2)*(Du-Dw+(c-k)*(v-r))])/np.sqrt(6)
def pair(n,method,atflat=False):
    y,old,mask,dx=prepare(n,method,atflat)
    t=0.;results=[];save={}
    for end in (0.,.05,.1,.2,.375,.5,.75,1.,1.5,2.,2.5,3.):
        y=evolve(y,t,end,dx,method,.44)
        old=evolve(old,t,end,dx,method,.44)
        t=end
        r=diagnostic(y,dx,3.)
        d=curvature(y,dx)[:,~mask]-curvature(old,dx)
        a=np.sqrt(np.sum(d*d,axis=0))
        H=(y[3]+2*y[4])/3
        V=np.exp(y[0]+2*y[1]);V0=np.exp(old[0]+2*old[1])
        tidal=np.sqrt(np.sum(curvature(y,dx)**2,axis=0))
        assert abs(tidal.max()-r['Rmax'])<1.e-9
        results.append(dict(method=method,n=n,t=t,extra=V.sum()/V0.sum()-1,oldPeak=a.max(),
               oldRMS=np.sqrt(np.average(a*a,weights=V0)),farOld=a[len(a)//2],
               newH=H[mask].mean(),oldH=H[~mask].mean(),maxNew=tidal[mask].max(),**r))
        if n==3584:
            save[str(t)]=np.stack((mask,H,tidal,np.r_[a,np.zeros(mask.sum())],V))
    print(method,n,'extra',results[0]['extra'],'peak delta',max(r['oldPeak'] for r in results),
          'last',*[float('%.6g'%results[-1][k]) for k in ('oldPeak','Hmaxerr','Rrms','Rmax','Hamiltonian','momentum','horizonCells')],flush=True)
    if save:
        prefix='matched' if atflat else 'paired'
        with (here/f'{prefix}_{method}.npz').open('xb') as f:np.savez(f,**save)
    return results
if __name__=='__main__':
    for n in (224,448,896,1792,3584):
        rows=pair(n,'metric')+pair(n,'angles')
        write(here/f'seam{n}.csv',rows)
