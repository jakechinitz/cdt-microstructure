from driver import *
from probe import read_v
def read(n='C21'):
 d=archive.parent/'large_volume_2026-12-08'/'smoke_test'/n
 cfg=json.loads((d/'cfg.json').read_bytes());cp=cfg['couplings']
 p=Path(cfg['input'])
 g=Geometry(arrays(p));b=g.counts()[1]
 v=read_v(d/'state.json')
 want=json.loads(next((d/'profile.jsonl').open()))
 return g,b,v,want,tuple(cp[k] for k in ('k0','Delta','k4','eps','target_N41')),cfg['seed']
def check0(g,b,v,want,cp,seed):
    g.backup();rng,stats=g.step(cp,g.info()['N4'],seed)
    h,u,p=g.pack();m=g.info()
    u=dict(u.tolist())
    a=sorted((k-int(b),t,u.get(k)) for k,t in v.items() if b<=k<h[1])
    print(len(a),sum(1 for i,t,l in a if t==l),a[:15],m['V']==want['prof'])
    g.restore()
if __name__=='__main__':check0(*read())
