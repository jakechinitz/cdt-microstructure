"""Repeat both literal four-neighbour rules on an actual metric schedule."""
from front import *
from conserve import adjusted
def run(fn,transfer,dt=.005):
    d=json.loads(fn.read_text());s=json.loads((fn.parent/'settings.json').read_text())
    n=s['n'];dist=front(n)
    if s['delay']==-3:dist=np.count_nonzero(np.indices((n,)*3)%3,axis=0)
    steps=round(s['duration']/dt)
    a=np.interp(np.arange(steps+1)*dt,np.arange(len(d['scales']))*s['dt'],d['scales'])
    g=Mesh(np.zeros_like(dist,bool));q=init_wave(g)
    rows=[];moves=iter(d['moves']);nextmove=next(moves,None)
    for j,h in enumerate(a):
        t=j*dt
        if j:q=wave(q,g,a[j-1],h,dt)
        if nextmove and t+1.e-9>=nextmove['t']:
            f=Mesh(dist<=nextmove['radius']);f.check()
            assert 2*f.N==nextmove['sites']
            q=transfer(q,g,f);g=f
            nextmove=next(moves,None)
        rows.append(dict(t=t,sites=2*g.N,**measure(q,g)))
    info=dict(source=fn.parent.name,transfer=transfer.__name__,end=rows[-1],peak=max(y['field'] for y in rows),charge=max(y['momentum'] for y in rows))
    print(info,flush=True)
    return dict(summary=info,rows=rows)
if __name__=='__main__':
    out=output('literal')
    for op in [packet,adjusted]:save(out/(op.__name__+'.json'),run(base/sys.argv[1]/'results.json',op))
