"""Holdout. One principal direction initially contracts. Same local solver.
Test existing marks through 1.05 and 1.5, no analytic solution in the evolution."""
from local import *
def principal(z):
    B=np.linalg.inv(z[0])@z[1]/2
    v=np.linalg.eigvals(B).real
    return float(v.min()),float(v.max())
def test():
    use(bounded)
    c=Control(L)
    # Homogeneous calibration of the anisotropic branch
    n=9;z=seed(n,3,1,0.,1.5);H0=np.sqrt(1+1.5**2/3)
    for _ in range(50):z=step(z,c,3,.01)
    err=abs(scale(z)**3/(np.cosh(1.5)+H0*np.sinh(1.5))-1)
    print('analytic error',err,flush=True);assert err<1e-6
    save(newdir('shearcheck')/'pass.json',dict(error=err))
def stress(n,dt,limit):
    use(bounded);assert list(home.glob('shearcheck_*/pass.json'))
    out=newdir('shear');c=Control(L);rows=[];moves=[]
    z=seed(n,3,1,.035,1.5);lo,hi=principal(z)
    assert lo<0 and hi>2
    s0=scale(z);start=time.perf_counter()
    for j in range(round(1.5/dt)+1):
        if j:
            z=step(z,c,3,dt)
            if pitch(z)>limit:
                v,rec=change(z,n+4);n+=4
                rec['time']=j*dt
                for q,f in [(z,'pre'),(v,'post')]:
                    r=c.readings(q[:2],3)
                    rec[f]=max(r['energy'],r['momentum'])
                moves.append(rec);z=v
        if j%round(.05/dt)==0:
            r=c.readings(z[:2],3);lo,hi=principal(z)
            r.update(t=j*dt,n=n,sites=2*n**3,smallest=lo,largest=hi,scale=scale(z)/s0,lapse_min=clock(z)[0].min())
            rows.append(r)
            if (len(rows)-1)%5==0:print(j,n,r['mean_rate'],r['smallest'],r['curvature_peak'],r['energy'],r['momentum'],flush=True)
            if j*dt in [1.05,1.5] or max(r['energy'],r['momentum'])>.05:
                check=abs(e.centered(z,c,3)-r['curvature_peak'])
                use(deriv);spectral=c.readings(z[:2],3);use(bounded)
                peak=max([max(t['energy'],t['momentum']) for t in rows]+[max(t['pre'],t['post']) for t in moves])
                passed=peak<.001 and min(a['lapse_min'] for a in rows)>0 and check<1e-5 and all(
                   max(abs(t['min_rate']-1),abs(t['max_rate']-1))<.01 and t['curvature_rms']<.05 and t['curvature_peak']<.1 for t in rows[-4:]) and rows[-1]['max_shear']<rows[0]['max_shear']
                summary=dict(peak=peak,passed=passed,centered_difference=check,dt=dt,limit=limit,seconds=time.perf_counter()-start)
                print(summary,flush=True)
                save(out/('check_%03d.json'%round(100*j*dt)),dict(summary=summary,rows=rows,moves=moves,spectral=spectral))
                if peak>.05:break
    with (out/'final.npz').open('xb') as f:np.savez_compressed(f,state=z,ports=graph(n))
if __name__=='__main__':
    test()
    stress(15,.01,.067)
