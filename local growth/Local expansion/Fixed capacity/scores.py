from pathlib import Path
import json,numpy as np
base=Path(__file__).resolve().parent
dirs={'history':'history_20261226_141655_774210','moving':'moving_20261226_141919_701831',
'tiles':'tiles_20261226_141619_279301','transport':'transport_20261226_141749_349583',
'isolate':'isolate_20261226_142114_157317','regional':'regional_20261226_141956_532851','larger':'larger_20261226_142242_902213'}
def read(tag,name):
    return json.loads((base/dirs[tag]/(name+'.json')).read_text())
def hist(name):return read('history',name)['rows']
def probes():
    for f in sorted((base/dirs['transport']).glob('*.json')):
        d=json.loads(f.read_text());ratio=np.prod(d['tensor'])**(1/3)
        yield f.stem,d,ratio
def waves():
    for n,tag,name in [(2,'moving','k2'),(3,'moving','k3'),(5,'isolate','mixed5'),(7,'larger','mixed7')]:
        yield n,read(tag,name)['rows']
def measured(r):
    # Independent of all stored lengths, momenta and fractional counters.
    return np.log(r[-1]['sites']/r[-5]['sites'])/(3*(r[-1]['time']-r[-5]['time']))
if __name__=='__main__':
    assert len(read('tiles','graphs'))==293
    for name in ['k1','k2','k4','k8','k16','k32','k64','k128','low','rest','fast','zero','blocked','half','long','nolink']:
        r=hist(name)
        assert all(abs((t['sites']/r[0]['sites'])**(1/3)/t['L']-1)<1.e-10 for t in r)
        print(name,measured(r),r[-1]['L'])
    assert measured(hist('blocked'))==0 and abs(measured(hist('k32'))-1)<.05
    assert abs(2*measured(hist('low'))-1)<.05 and measured(hist('zero'))<.3
    p=list(probes());assert len(p)==11
    print('worst determinant length difference',max(abs(x-1) for f,d,x in p))
    print('worst mean-hop difference',max(abs(d['distance_scale']/d['scale']-1) for f,d,x in p))
    print('tensor range',min(min(d['tensor']) for f,d,x in p),max(max(d['tensor']) for f,d,x in p))
    for n,r in waves():
        print(n,r[-1]['sites'],r[-1]['moves'],[round(t['error']*100,4) for t in r])
        assert max(abs(t['meanp']) for t in r)<1e-8
    print('uniform, worst corrected',max(r['wave_vs_count'] for r in read('isolate','uniform3')))
