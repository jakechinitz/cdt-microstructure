from filtering import *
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
        if z is not None:
            G=receive(g.adj,g.pos,z,n,ridge)
            z=z.astype(np.float32).astype(np.float64)
            oldbase,oldpos,oldmask,oldN=g.anchor,g.pos,g.mask.ravel(),g.N
            del g;gc.collect()
        g=prepare(m,settings)
        target=np.exp(1j*(g.pos@k))
        if z is None:z=np.array([target.real,omega*target.imag])
        else:
            z=shift(z,G,oldpos,g.pos,oldbase,oldmask,g.parent,g.sub,n,oldN,g.N)
            del G,oldbase,oldpos
            z=correct(g,z,(2/3,)*4)
        q,p=z
        error=lambda:np.sqrt(2*g.vol@((q-(target*f).real)**2)/g.vol.sum())/abs(f)
        j0,j1=times[i:i+2]
        steps=int(np.ceil((j1-j0)*n/.045-1e-6))
        cfl=int(np.ceil((j1-j0)*np.sqrt(2*np.max(g.factor*g.w.sum(1)))/(1.96*scale(j0))))
        steps=[92,190,194,199,17][i]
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
    return dict(geometry=prepare.stats,n=n,seed=seed,rule=rule,settings=settings,axis=axis,ridge=ridge,force_calls=calls,rows=rows,peak=peak)

if __name__=='__main__':
    dest=out("directions")
    for spec in sys.argv[1:]:
        name,rule,seed,xyz=spec.split(',')
        axis={'short':[1,-1,0],'x':[1,0,0],'long':[1,1,1]}[xyz]
        d=fixed(45,int(seed),rule,(14,0,131072),axis,4.)
        print(name,d['peak'],flush=True)
        save(dest/(name+'.json'),d)
