"""Read-only check of two archived rows. No simulation or file writes."""
import json
from pathlib import Path
from math import log, sqrt, isclose
root = Path('C:/cdt_phase_test/large_volume_2026-12-08/runs')
def read(name,sw):
    d = root/name
    cfg=json.loads((d/'cfg.json').read_text())
    assert not cfg['gate']
    c=cfg['couplings']
    assert isclose(c['k0']+6*c['Delta'],6*log(2), abs_tol=1e-10)
    with (d/'profile.jsonl').open('rb') as f:
        for line in f:
            if line.startswith(b'{"sw": '+str(sw).encode()+b','):
                z=json.loads(line)
                assert z['sw']==sw and sum(z['prof'])==z['n41']
                print(name,sw,'maxdeg',z['maxdeg'],'max_slice',max(z['prof']))
                return tuple(z[k] for k in ('n0','n41','n32')),z['maxdeg'],c
    raise ValueError((name,sw))
if __name__=='__main__':
    a,x,c=read('H1',1201118)
    b,y,d=read('H4',1350330)
    assert a==b==(40698,259996,330606) and c==d
    assert (x,y)==(10962,15767)
    print('counts',a,'difference relative to H1',y/x-1)
    D=c['Delta']
    mu=D-.304774619960
    print('curvature only',6*log(2),mu+D,mu)
    print('Euclidean volume ratio',sqrt(77/53))
    print('Lorentzian volume ratio',sqrt(91/59))
