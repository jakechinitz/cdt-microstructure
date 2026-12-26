"""Nested local approximation of missing fine-grid values during a front.
Only the active sites have independent state. Inactive places are interpolated
at every RK stage. Full arrays are temporary storage for the stencil."""
from front import *
import frame
def expand(x,n):
    return grow(x.transpose(1,2,3,0,4,5).reshape(n**3,27),n).reshape((3*n,)*3+(3,3,3)).transpose(3,0,1,2,4,5).copy()
def shadow(z,n,mask):
    if mask.all():return z
    x=expand(z[:,::3,::3,::3],n)
    for i in range(3):mask=mask.repeat(3,i)
    return np.where(mask[None,...,None,None],z,x)
def advance(z,n,m,c,vac,dt):
    if not m.any() or m.all():return step(z,c,vac,dt)
    def rhs(w):
        return frame.rhs(shadow(w,n,m),c,vac)
    u=frame.rhs(z,c,vac);v=rhs(z+.5*dt*u);w=rhs(z+.5*dt*v);y=rhs(z+dt*w)
    return shadow(z+dt/6*(u+2*v+2*w+y),n,m)
def residual(y):return max(y['energy'],y['momentum'])
def drive(n=9,threshold=.086,delay=.02,dt=.01,vac=3,anis=0.,duration=1.05):
    use(bounded)
    out=output('metric')
    start=time.perf_counter();settings=dict(n=n,threshold=threshold,delay=delay,dt=dt,vac=vac,anis=anis,duration=duration)
    save(out/'settings.json',settings)
    c=Control(L);z=seed(n,vac,1,.035,anis);init=scale(z)
    launch=None;reach=0.;prevspeed=0.
    m=np.zeros((n,)*3,bool);rows=[];moves=[];scales=[]
    dist=front(n)
    if delay==-3:
        assert n%3==0
        dist=np.count_nonzero(np.indices((n,)*3)%3,axis=0)
    for j in range(round(duration/dt)+1):
        t=j*dt
        if j:z=advance(z,n,m,c,vac,dt)
        scales.append(scale(z))
        if launch is None:
            # First tested site, fixed by translational symmetry of the template
            p=L/n*(np.sqrt(np.linalg.det(z[0,0,0,0]))/abs(np.linalg.det(F)))**(1/3)
            if p>threshold:
                if delay==-3:
                    eligible=L/n*(np.sqrt(np.linalg.det(z[0][dist==0]))/abs(np.linalg.det(F)))**(1/3)
                    assert eligible.min()>threshold
                launch=t
        change=False
        if delay<0 and launch is not None:
            # Bound the coordinate speed in every direction by lapse/sqrt(lambda_max)
            # less shift norm. Coordinate path (1,1,1)/4 then (3,-1,-1)/4.
            a,b=clock(z)
            speed=np.min(a/np.sqrt(np.linalg.eigvalsh(z[0])[...,-1])-np.linalg.norm(b,axis=-1))
            assert speed>0
            reach+=.95*min(prevspeed,speed)*dt/((np.sqrt(3)+np.sqrt(11))*L/n/4)
            prevspeed=speed
        if launch is not None and not m.all():
            new=dist<=reach if delay<0 else (t+1.e-9>=launch+delay*dist)
            if np.any(new!=m):
                before=c.readings(z[:2],vac)
                if not m.any():z=expand(z,n)
                assert np.all(new>=m)
                g=Mesh(new);link=g.check()
                assert np.max(abs(z-shadow(z,n,new)))<1.e-9
                m=new;change=True
        if change or j%round(.05/dt)==0:
            y=c.readings(z[:2],vac);y.update(t=t,parents=int(m.sum()),scale=scale(z)/init,lapse=clock(z)[0].min())
            rows.append(y)
            if change:
                moves.append(dict(t=t,radius=int(dist[m].max()),**link,volume=abs(y['volume']/before['volume']-1),pre=residual(before),post=residual(y)))
            if change or j%round(.25/dt)==0:print(t,y['parents'],residual(y),y['curvature_peak'],flush=True)
            if residual(y)>.05:break
    last=rows[-1]
    peak=max([residual(y) for y in rows]+[r['pre'] for r in moves])
    check=abs(centered(z,c,vac)-last['curvature_peak'])
    tail=[y for y in rows if y['t']>=duration-.15001]
    summary=dict(seconds=time.perf_counter()-start,peak=peak,launch=launch,rate=last['mean_rate'],scale=last['scale'],
       worst=last['curvature_peak'],jump=max((x['volume'] for x in moves),default=0),centered=check,
       finished=bool(m.all()),passed=bool(last['t']>=duration-1.e-8 and vac==3 and m.all() and peak<.001 and check<1.e-5
       and min(y['lapse'] for y in rows)>0 and last['max_shear']<rows[0]['max_shear']
       and all(abs(y['min_rate']-1)<.01 and abs(y['max_rate']-1)<.01 and y['curvature_rms']<.05 and y['curvature_peak']<.10 for y in tail)))
    save(out/'results.json',dict(summary=summary,rows=rows,moves=moves,scales=scales))
    print(summary,flush=True)
    with (out/'end.npz').open('xb') as f:np.savez_compressed(f,state=z,mask=m)
    return out
if __name__=='__main__':
    assert list(base.glob('gates_*/ok.json'))
    drive()
