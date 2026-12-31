from winding import *
import time
def load(p):
    m=json.loads(p.with_suffix('.json').read_bytes())
    assert sha(p)==m['sha']
    with np.load(p) as z:return tuple(z[x].copy() for x in 'hvp'),m
def ed(S):
    return [set(map(tuple,unique_simplices(t,2,int(t.max())+1)[0])) for t in S]
def one(i):
    home=base/'pilot'/str(i)
    meta=json.loads((home/'run.json').read_bytes())
    d,coords=start(meta['source'],meta['bulk'])
    old=keys(d);E=ed(slices(d));rows=[]
    for k in range(16):
        guard.gate()
        meshdata,m=load(home/f's{k:02d}.npz')
        a=both(meshdata,coords)
        assert np.allclose(a[:,0,:],rows[0]['a'][:,0,:] if rows else a[:,0,:],atol=1e-9)
        assert keys(meshdata)[0]==old[0]
        if k==15:
            err=abs(a-both(perm(meshdata),coords,True)).max()
            assert err<1e-7
            ed1=ed(slices(meshdata))
            meta.update(gauge_error=err,edges_remaining=[len(j&h)/len(j) for j,h in zip(E,ed1)])
        rows.append(dict(k=100*k,a=a,volume=m['info']['N41'],n32=m['info']['N32'],kept=m['kept'],old=m['old']))
    meta['rows']=rows
    put(base/f'reading{i}.json',meta)
    print(i,meta['source'],meta['bulk'],'last',np.round(a[:,:,0],4).tolist(),'max MiB',guard.mem(),flush=True)
def report():
    out=[json.loads((base/f'reading{i}.json').read_bytes()) for i in range(6)]
    x=np.array([[r['a'] for r in s['rows']] for s in out])
    sig=np.array([s['source']/2 for s in out]);init=np.array([s['bulk'] for s in out])
    assert len(set(zip(sig,init)))==6
    z=x[:,:,:,:,0]+1j*x[:,:,:,:,1]
    z=(z[:,:,0,:]+z[:,:,1,:].conj())*.5
    ref=z[sig==1,0,0].mean().real
    z=z/ref
    res=[]
    for band in (slice(0,1),slice(6,11),slice(11,16)):
        a=z[:,band,:].mean(1)
        bystart=np.array([(a[(sig==1)&(init==k)][0]-a[(sig==-1)&(init==k)][0])/2 for k in [-1,1]])
        start_effect=(a[init==1].mean(0)-a[init==-1].mean(0))/2
        off=a[sig==0].mean(0)-a[sig!=0].mean(0)
        r=dict(by_start=bystart.real,source=bystart.real.mean(0),memory=start_effect.real,neutral=off.real,
               imaginary_source=bystart.imag.mean(0),imaginary_memory=start_effect.imag,per_run=a.real,
               coherence=x[:,band,:,:,2].min((0,1,2)),coverage=x[:,band,:,:,3].max((0,1,2)))
        res.append(r)
        print(band,*(f'{k}={np.round(v,4)}' for k,v in r.items() if k!='per_run'))
    checks=[]
    for i,s in enumerate(out):
        rr=s['rows'][-5:]
        check=dict(source=s['source'],start=s['bulk'],volume=np.mean([r['volume'] for r in rr]),retained=np.mean(rr[-1]['kept'][1:]),old=np.mean(rr[-1]['old'][1:]),edges=np.mean(s['edges_remaining'][1:]),max_kept=max(rr[-1]['kept'][1:]),gauge=s['gauge_error'])
        print('checks',i,check)
        checks.append(check)
    put(base/'scores.json',dict(ref=ref,bands=res,checks=checks))
if __name__=='__main__':
    job=guard.limit()
    for i in range(6):
        if (base/f'reading{i}.json').exists():continue
        if not (base/'pilot'/str(i)/'s15.json').exists():break
        one(i)
    if (base/'pilot/done.json').exists() and (base/'reading5.json').exists():report()
