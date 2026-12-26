"""Qualification for the smooth control. No permission to run the finite scheme."""
from angular import *
import suite

def paths(n,sub):
    if n==17 and sub==4:
        return folder.parent/'Readiness'/'frame_20261225_215517_955722','n17'
    return folder/'testframe_20261225_220148_283049',f'n{n}_s{sub}'
def loadz(n,sub,j):
    path,tag=paths(n,sub)
    if tag=='n17' and j in (15,25,35):
        z=loadz(n,sub,j-5)
        for _ in range(20):z=step(z,Control(8),0,.1)
        return z
    return np.load(path/(tag+('j' if tag=='n17' else '_j')+str(j)+'.npy'))
def basic():
    tests=[]
    def check(group,name,ok,**kwargs):
        tests.append(dict(name=name,ok=bool(ok),group=group))
    for f in (suite.wiring,suite.metric_checks,suite.short):f(check)
    fastsetup()
    c=Control(8.)
    z=init(start(11))
    v=rhs(z,c,0)
    mismatch=abs(v[1]-c.acceleration(*z[:2],0)).max()
    check('frame','initial_rhs',mismatch<1e-9)
    def rev(x):
        x=x.copy();x[1]*=-1;x[2,...,1,:]*=-1
        return x
    f=step(z,c,0,.01)
    err=abs(rev(step(rev(f),c,0,.01))-z).max()
    check('frame','reverse',err<1e-8)
    for H in (-1.,0.,.5,1.,1.3):
        g=np.broadcast_to(EYE,(9,9,9,3,3))
        x=init(np.stack([g,2*H*g]))
        res=rhs(x,c,3*H*H)
        check('frame','rate'+str(H),max(abs(res[1]-4*H*H*g).max(),abs(res[2]).max())<1e-10)
    return tests

if __name__=='__main__':
    out=folder/('gate_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    print(out,flush=True)
    tests=basic()
    write(out/'basic.json',tests)
    print('failed fixtures',[x for x in tests if not x['ok']],flush=True)
    rows=[];checks=[]
    for n,sub in [(17,4),(21,4),(17,2)]:
        p,tag=paths(n,sub)
        d=json.loads((p/(tag+'.json')).read_text())
        peak=max(max(x['energy'],x['momentum']) for x in d)
        rows.append(dict(n=n,sub=sub,reach=d[-1]['reach'],volume=d[-1]['volume'],max_constraint=peak,mean=d[-1]['mean_rate']))
        for j in range(0,42,5):
            if n==17 and sub==2:break
            z=loadz(n,sub,j)
            checks.append(dict(grid=n,j=j,**checkangles(z,16 if n==17 else 20)))
        checks.append(dict(grid=n,j=41,**checkangles(loadz(n,sub,41),16 if n==17 else 20)))
        print(rows[-1],checks[-1],flush=True)
    ok=all(t['ok'] for t in tests) and all(r['reach']>=1 and r['max_constraint']<.001 for r in rows)
    ok=ok and rows[1]['max_constraint']<rows[0]['max_constraint']
    e=max(abs(r[name]/rows[0][name]-1) for r in rows for name in ('mean','volume'))
    peak=max(x['extrapolated'] for x in checks)
    ok=ok and e<.001 and peak<.001
    print('peak',peak,'refinement',e,'control',ok)
    write(out/'gate.json',dict(rows=rows,checks=checks,refine=e,peak=peak,control=ok,finite=False))
