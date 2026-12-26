from evaluate import *
path=directory/'sweep_20261226_133611_828860'/'c0.json'
c=np.array(json.loads(path.read_text())['actual'])
def fixed(n,seed,rule,settings=(12,2,2),axis=(1,0,0),ridge=.03,fast=False):
    from geometry import coeff as link_parameters
    prepare=Update(link_parameters())
    start=time.perf_counter()
    data=json.loads((home/'gravity_20261226_120159_986117'/'metric.json').read_text())
    scale=lambda t:np.interp(t,np.arange(106)*.01,data['scales'])
    k=np.array(axis)*2*np.pi/n
    omega=np.linalg.norm(np.linalg.solve(F.T,k))*n/L
    f=1+0j;v=-1j*omega
    times=[0,.35,.53,.75,1.03,1.05]
    z=None;rows=[];peak=0;calls=0
    for i,m in enumerate([np.zeros((n,)*3,bool)]+list(fronts(n,seed,rule))):
        if z is not None:g,z=pulse.move(g,z,prepare,m)
        else:g=prepare(m,settings)
        target=np.exp(1j*(g.pos@k))
        if z is None:z=np.array([target.real,omega*target.imag])
        q,p=z
        error=lambda:np.sqrt(2*g.vol@((q-(target*f).real)**2)/g.vol.sum())/abs(f)
        j0,j1=times[i:i+2]
        steps=int(np.ceil((j1-j0)*n/.045-1e-6))
        cfl=int(np.ceil((j1-j0)*np.sqrt(4*(n/L)**2*(198 if i else 8))/(1.96*scale(j0))))
        steps=preset[i]
        assert steps>=cfl
        calls+=steps+1
        h=(j1-j0)/steps
        a=scale(np.linspace(j0,j1,steps+1));mid=scale(np.linspace(j0+h/2,j1-h/2,steps))
        pre=error();peak=max(peak,pre)
        for j in range(steps+1):
            coeff=h*a[j]*(.5 if j in (0,steps) else 1)
            drift=h/mid[j]**3 if j<steps else 0.
            advance(q,p,g.adj,g.w,g.factor,coeff,drift,j<steps)
            v-=coeff*omega**2*f;f+=drift*v
            if j%20==0 or j==steps:peak=max(peak,error())
        r=dict(stage=i,split=m.sum(),D=np.linalg.eigvalsh(g.D).tolist(),error=error(),before=pre,steps=steps,cfl=cfl,
               zero=abs(g.vol@p)/g.vol.sum()/omega,seconds=time.perf_counter()-start)
        rows.append(r);print(i,'%.4g'%r['error'],'%.4g'%r['zero'],np.round(r['D'],3),'%.1fs'%r['seconds'],flush=True)
        if peak>10 or not np.isfinite(r['error']):break
    return dict(geometry=prepare.stats,n=n,seed=seed,rule=rule,settings=settings,axis=axis,force_calls=calls,rows=rows,peak=peak)


if __name__=='__main__':
    o=out('confirm')
    for arg in sys.argv[1:]:
        mode,r,seed=arg.split(',')
        tag=mode+r+seed
        if mode=='pulse':go(o,tag,c,r,int(seed))
        else:
            pulse.move=use(c)
            ans=fixed(45,int(seed),r,settings,[1,-1,0])
            save(o/(tag+'.json'),ans)
