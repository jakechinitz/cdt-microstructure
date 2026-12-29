"""Offline engineering checks only. Never invoke driver.run or start a new chain."""
from driver import *
import exact, replay, fresh
import itertools, datetime
def validate():
    if not __debug__:raise RuntimeError('assertions required')
    stamp=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    out=home/('checks_'+stamp);out.mkdir()
    a=dict(signature=signature(),exact=exact.tests(),historical=exact.overlap(),fresh={},replay={},folder=out.name)
    for s,b in json.loads((home/'exchange2.dll.json').read_text()).items():assert sha(Path(s))==b
    for i,dims in [(8171,(1,2,2,2)),(3299,(1,1,2,3))]:
        p=home/f'fresh{i}.json'
        orig=json.loads((home/f'audit{i}.txt').read_bytes())
        assert orig['verify_ok'] and orig['links_checked'] and not orig['link_failures'] and not orig['foliation_slice_defects']
        assert orig['N41']==64000 and orig['volume_profile']==[800]*80
        s,info=fresh.make(i,dims)
        assert json.dumps(s).encode()==p.read_bytes()
        assert orig['max_vertex_order']==info['peak']
        del s
        a['fresh'][p.name]=dict(hash=sha(p),peak=info['peak'],N0=orig['N0'],N41=orig['N41'],N32=orig['N32'],links=True)
        print('independent mesh',i,'OK',flush=True)
    for n in ('C40','C40B','C15','C15B'):
        a['replay'][n]=replay.replay(n)
        assert min(a['replay'][n]['accepted'])>0 and a['replay'][n]['rollback']
        print('replayed',n,flush=True)
    paths=[home/'fresh8171.json',archive/'C40/pilot.json',home/'fresh3299.json',archive/'C15/pilot.json']
    X=[init(p,i) for i,p in enumerate(paths)]
    assert sha(paths[1])=='a1ccaaa15763a2f5d0a5435b763c5bcdfc3928fbe950d2f220679be5dd59d96d'
    assert sha(paths[3])=='21d44736189ef907ca958346ec241e8e9c252f67094dcf8c3260541a7645696c'
    assert len(set(x['m']['N0'] for x in X[:3]))==3
    a['initial_scores']=[x['q'] for x in X]
    # Exercise the actual adjacent exchange routine against all conditional pairs.
    class Draw:
        def __init__(self,u):self.u=u
        def random(self):return self.u
    checks=0
    for P in itertools.permutations(X):
        for parity in range(2):
            for u in [0.,.1,.5,.9,.9999999]:
                Z=list(P);w=exchange(Z,LAM,parity,Draw(u))
                for i,j,ia,ib,lr,ok in w:
                    log=(LAM[i]-LAM[j])*(min(P[j]['q'],.25)-min(P[i]['q'],.25))
                    assert math.isclose(lr,log,abs_tol=1e-12)
                    assert ok==(u<math.exp(log))
                    assert Z[i] is P[j if ok else i] and Z[j] is P[i if ok else j]
                    checks+=1
    gen=np.random.default_rng(13350)
    streams=[v['rng'] for v in a['replay'].values()]
    for i in range(7):exchange(X,LAM,i,gen)
    dest=checkpoint(out,7,X,streams,gen)
    k,Y,r,rgen=restore(dest)
    assert k==7 and r==streams and all(replay.same(x['g'].pack(),y['g'].pack()) for x,y in zip(X,Y))
    for i in range(7,107):
        assert exchange(X,LAM,i,gen)==exchange(Y,LAM,i,rgen)
        assert [state(x) for x in X]==[state(y) for y in Y]
    a['slot_checks']=checks;a['resumed_exchange_schedules']=100
    a['ok']=True
    write(out/'result.json',a)
    if not (home/'validation.json').exists():write(home/'validation.json',a)
    print('PASS',out.name,checks,a['initial_scores'])
if __name__=='__main__':validate()
