"""Release nested metric values on local volume thresholds."""
from topology import *
from metric_front import *
def gravity(vac=3,seedkey=931):
    n=9;dt=.01
    use(bounded);c=Control(L);out=result('gravity')
    z=seed(n,vac,1,.035)
    xyz=np.random.default_rng(seedkey).random((n,)*3)
    activation=.34+.69*xyz
    def local_pitch(z):
        g=z[0];s=len(g)//n
        return np.log(np.linalg.det(g[::s,::s,::s]))/6
    log0=local_pitch(z);m=np.zeros_like(xyz,bool)
    start=scale(z);rows=[];scales=[];jumps=[];masks=[]
    for j in range(106):
        if j:z=advance(z,n,m,c,vac,dt)
        scales.append(scale(z));t=j*dt
        if j in (35,53,75,103):
            was=c.readings(z[:2],vac)
            height=local_pitch(z)-log0
            new=m|(height>=activation)
            if new.any() and not m.any():z=expand(z,n)
            m=new;masks.append(m.copy())
            now=c.readings(z[:2],vac)
            jumps.append(dict(t=t,split=m.sum(),low=height.min(),high=height.max(),pre=residual(was),post=residual(now),jump=abs(now['volume']/was['volume']-1)))
            print(jumps[-1],flush=True)
        if j%5==0 or j in (53,103):
            r=c.readings(z[:2],vac);r.update(t=t,split=m.sum(),scale=scale(z)/start,lapse=clock(z)[0].min())
            rows.append(r)
            if residual(r)>.05:break
    if m.all() or not m.any():difference=abs(centered(z,c,vac)-rows[-1]['curvature_peak'])
    else:difference=None
    peak=max([residual(r) for r in rows]+[x['pre'] for x in jumps])
    info=dict(vac=vac,seed=seedkey,peak=peak,centered=difference,scale=rows[-1]['scale'],worst=rows[-1]['curvature_peak'])
    print(out.name,info,flush=True)
    save(out/'metric.json',dict(summary=info,rows=rows,moves=jumps,scales=scales))
    with (out/'actual.npz').open('xb') as f:np.savez_compressed(f,masks=np.array(masks),z=z)
if __name__=='__main__':gravity(0);gravity()
