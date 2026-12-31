from rig import *
from time import perf_counter
def main():
    job=guard.limit()
    out=base/'pilot'
    out.mkdir(exist_ok=False)
    manifest={str(f.name):sha(f) for f in (base/'PILOT.md',base/'rig.py',Path(__file__),base/'validation.json',base/'build.json',base/'boundary.dll')}
    put(out/'before.json',manifest)
    for i,(a,b) in enumerate([(2,-1),(-2,1),(0,-1),(0,1),(-2,-1),(2,1)]):
        guard.gate()
        path=out/str(i);path.mkdir()
        data,coords=start(a,b);g=api.Geometry(data)
        g.audit();z=keys(data);seed=331073+137*i
        cpv=cp(5184)
        put(path/'run.json',dict(source=a,bulk=b,seed=seed,cp=cpv))
        t=perf_counter();stream='';stats=np.zeros(22,'i8')
        for j in range(16):
            guard.gate()
            if j:
                stream,r=step(g,1036800,cpv,seed,stream)
                stats+=r
            g.audit(j in [0,15])
            x=g.pack()
            slices0=keys(x)
            assert z[0]==slices0[0] and all(len(k)>0 for k in slices0)
            nm=path/f's{j:02d}.npz'
            with nm.open('xb') as fp:np.savez(fp,h=x[0],v=x[1],p=x[2])
            m=g.info()
            assert abs(m['N41']-5184)<650 and m['N4']<24000
            put(path/f's{j:02d}.json',dict(sha=sha(nm),state=stream,stats=stats,info=m,
                 kept=[len(t&u)/len(t) for t,u in zip(z,slices0)],
                 old=[float(np.mean([int(q) in set(x[1][:,0].tolist()) for q in np.where(coords[:,3]==k)[0]])) for k in range(6)]))
            if j%5==0:print(i,a,b,j*100,m['N41'],m['N4'],round(perf_counter()-t,1),guard.mem(),flush=True)
        del g
    put(out/'done.json',manifest)
if __name__=='__main__':main()
