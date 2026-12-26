from pathlib import Path
import json
import numpy as np
base=Path(__file__).resolve().parent
def load(file):return json.loads((base/file).read_text())
wave_runs=[load(x)['rows'] for x in ['../larger_20261226_142242_902213/mixed7.json','waves_20261226_142956_198351/w4_7.json','waves_20261226_142956_198351/w5_6.json','waves_20261226_143401_607970/w6_6.json']]
q=load('algebra_20261226_143556_708980/result.json')
widths=[load(f'width_20261226_143706_471078/n{k}.json') for k in (16,32,64)]
if __name__=='__main__':
    for i,r in enumerate(wave_runs):
        print(r[-1]['sites'],r[-1]['moves'],[round(100*a['error'],4) for a in r])
        assert (max(a['error'] for a in r)<.05)==(i>=2)
        assert max(abs(a['meanp']) for a in r)<1e-8
    assert all(a['sites']==b['sites'] for a,b in zip(wave_runs[0],[x for x in wave_runs[1] if x['side'] in ('start','end')]))
    assert q['graph']==231 and max(x['test'] for x in q['rows'])<1e-9
    assert max(x['force'] for x in q['spatial'])<1e-12 and q['kinetic']<1e-12
    for w in widths:
        assert w['cutoff_error']<1e-9 and np.all(np.array(w['ratio'])<=np.array(w['bound'])+1.e-10)
        print(w['k0'],w['smooth'][-1],w['ratio'][-1],w['bound'][-1])
    print('Saved checks passed')
