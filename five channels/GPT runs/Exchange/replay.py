"""Two recorded transitions, including an attempted block rollback and in-memory reload."""
from driver import *
def same(a,b):
    return all(np.array_equal(i,j) for i,j in zip(a,b))
def replay(n):
    folder=archive/n
    cfg=json.loads((folder/'cfg.json').read_bytes())
    extra=json.loads((folder/'pilot.json').read_bytes())['extra']
    seed=cfg['seed'];r0='' if cfg['reseed'] else extra['cdt4_engine']['rng_state']
    cp=(*CP[:2],extra['born_k4'],*CP[3:])
    raw=arrays(folder/'pilot.json')
    g=Geometry(raw);m=g.info();x=dict(g=g,q=score(m),m=m,id=0)
    assert same(raw,g.pack())
    with (folder/'profile.jsonl').open() as f:want=[json.loads(next(f)) for _ in range(2)]
    def match(y,k):
        a=want[k];b=y['m']
        assert [a['prof'],a['n0'],a['n41'],a['n32'],a['maxdeg']]==[b['V'],b['N0'],b['N41'],b['N32'],max(b['O'])],(n,k,a['n0'],b['N0'],sum(i!=j for i,j in zip(a['prof'],b['V'])))
    q0=x['q'];r1,t=advance(x,0,m['N4'],seed,r0,.5,cp)
    match(x,0)
    q1=x['q'];snap=g.pack()
    new=Geometry(snap);y=dict(id=0,m=new.info(),q=q1,g=new)
    r2,t2=advance(x,0,x['m']['N4'],seed,r1,.5,cp)
    match(x,1)
    rr,tt=advance(y,0,y['m']['N4'],seed,r1,.5,cp)
    assert r2==rr and t2==tt and same(g.pack(),new.pack())
    restored=False
    if min(.25,q1)!=min(.25,q0):
        a=Geometry(raw)
        z=dict(id=0,m=m,q=q0,g=a)
        rr,rej=advance(z,(-16. if q1>q0 else 16.),m['N4'],seed,r0,.999999999999,cp)
        assert not rej['taken'] and rr==r1 and rr!=r0 and same(raw,a.pack())
        rr,t3=advance(z,0,m['N4'],seed,r0,.5,cp)
        assert t==t3 and rr==r1 and same(a.pack(),snap)
        restored=True
    return dict(first_two_profiles=True,counts=True,peak=True,reload=True,rollback=restored,accepted=(np.array(t['stats'])+np.array(t2['stats']))[:,2].tolist(),rng=r2)
if __name__=='__main__':
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
    for n in ('C40','C40B','C15','C15B'):print(n,replay(n),flush=True)
