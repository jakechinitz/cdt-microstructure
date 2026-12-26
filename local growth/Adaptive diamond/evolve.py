from model import *
from functools import lru_cache
def centered(z,c,vac,dt=.001):
    f=step(z,c,vac,dt);b=step(z,c,vac,-dt)
    dv=(8*(f[1]-b[1])-(step(f,c,vac,dt)[1]-step(b,c,vac,-dt)[1]))/(12*dt)
    a,u=clock(z)
    _,connection,_=c.geometry(z[0])
    da=grad(a,L)
    Hess=grad(da,L)-dot('kij,k->ij',connection,da)
    lie=2*sym(grad(u,L)@z[1])+sum(ext(u[...,i])*deriv(z[1],i,L) for i in range(3))
    normal=(dv-lie-2*Hess)/ext(a)
    return c.readings(z[:2],vac,normal)['curvature_peak']
def shift(y,k):
    n=y.shape[1]
    x=fftfreq(n)
    return ifftn(fftn(y,axes=(1,2,3))*np.exp(2j*np.pi*k*(x[:,None,None]+x[None,:,None]+x[None,None,:])),axes=(1,2,3))
def moveprobe(q,n,m):
    # Sample each sublattice with its actual offset (1/4,1/4,1/4).
    a,b=q.reshape(2,2,n,n,n).transpose(1,0,2,3,4)
    return np.concatenate((transfer(a,m).reshape(2,-1),
             shift(transfer(shift(b,-.25),m),.25).reshape(2,-1)),axis=1)
k2=(2*np.pi/L)**2*np.linalg.inv(G)[0,0]
def wave(q,n,a0,a1,dt):
    m=n**3*2
    def rhs(x,a):
        return np.stack([x[1]/a**3,a*np.r_[lap(x[0,:m],n),-k2*x[0,-1]]])
    h=(a0+a1)*.5
    f=rhs(q,a0);g=rhs(q+dt*f/2,h);l=rhs(q+dt*g/2,h);r=rhs(q+dt*l,a1)
    return q+dt/6*(f+2*g+2*l+r)
def info(q,n):
    v=q[0,:-1];u=eigen(n)[0];ref=q[0,-1]
    a=np.vdot(u,v)/len(v)
    return dict(probe=float(abs(a)),ref=float(abs(ref)),mode_error=float(abs(a-ref)/abs(ref)),
                leakage=float(np.linalg.norm(v-a*u)/np.linalg.norm(v)))
def run(n,pattern,vac,dt,limit):
    assert list(home.glob('gate_*/pass.json'))
    out=newdir('run');t0=time.perf_counter()
    z=seed(n,vac,pattern)
    u=np.r_[eigen(n)[0],1.]
    q=np.stack([u,-1j*np.sqrt(k2)*u])
    c=Control(L);start=scale(z)
    rows=[];moves=[]
    args=dict(initial=n,vac=vac,pattern=pattern,dt=dt,limit=limit)
    save(out/'settings.json',args)
    steps=round(1.05/dt);gap=round(.05/dt)
    for j in range(steps+1):
        if j:
            a0=scale(z);z=step(z,c,vac,dt);a1=scale(z)
            q=wave(q,n,a0,a1,dt)
            if limit and pitch(z)>limit:
                before=c.readings(z[:2],vac);v,rec=change(z,n+4)
                after=c.readings(v[:2],vac)
                r=moveprobe(q[:,:-1],n,n+4)
                rec.update(time=j*dt,old_balance=max(before['energy'],before['momentum']),
                    new_balance=max(after['energy'],after['momentum']),rate_jump=abs(before['mean_rate']-after['mean_rate']),
                    wave_roundtrip=abs(moveprobe(r,n+4,n)-q[:,:-1]).max(),shear_jump=abs(before['max_shear']-after['max_shear']))
                moves.append(rec);n+=4
                q=np.column_stack([r,q[:,-1]]);z=v
                print('refine',n,j*dt,rec['new_balance'],flush=True)
        if j%gap==0:
            a,b=clock(z)
            y=c.readings(z[:2],vac)
            y.update(t=j*dt,n=n,sites=2*n**3,volume_ratio=(scale(z)/start)**3,scale=scale(z)/start,
                    lapse_min=a.min(),lapse_max=a.max(),**info(q,n))
            rows.append(y)
            if j%(5*gap)==0: print(j,n,y['curvature_peak'],y['energy'],flush=True)
            if max(y['energy'],y['momentum'])>.05 or a.min()<=0:break
    peak=max([max(y['energy'],y['momentum']) for y in rows]+[max(e['old_balance'],e['new_balance']) for e in moves])
    tail=rows[-4:];y=rows[-1]
    check=abs(centered(z,c,vac)-y['curvature_peak'])
    passed=(len(rows)==22 and peak<.001 and min(x['lapse_min'] for x in rows)>0 and check<1.e-5
        and vac==3 and all(max(abs(x['min_rate']-1),abs(x['max_rate']-1))<.01 and
        x['curvature_rms']<.05 and x['curvature_peak']<.1 for x in tail) and y['max_shear']<rows[0]['max_shear'])
    summary=dict(**args,seconds=time.perf_counter()-t0,moves=len(moves),sites=2*n**3,rate=y['mean_rate'],scale=y['scale'],
           peak=peak,curvature=y['curvature_peak'],probe_error=y['mode_error'],centered_difference=check,passed=passed)
    print(summary,flush=True)
    save(out/'results.json',dict(summary=summary,moves=moves,rows=rows))
    with (out/'final.npz').open('xb') as f:np.savez_compressed(f,state=z,probe=q,ports=graph(n))
if __name__=='__main__':
    for arg in sys.argv[1:]:
        n,p,v,d,u=map(int,arg.split(','))
        run(n,p,v,d/1000,u/1000)
