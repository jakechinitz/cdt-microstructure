"""Read-only diagnostics from saved large runs. No network reruns needed."""
from pathlib import Path
import json
base=Path(__file__).resolve().parent
def load(name):
    return json.loads((base/(name+'.json')).read_text())
s='sweep_20261226_133611_828860/'
c='confirm_20261226_133752_179043/'
l='longer_20261226_134006_062298/'
def pulse_scores():
    for name in [s+'case0',c+'pulseseed1207',c+'pulsethreshold1208',c+'pulseseed1208',l+'pulsethreshold1208',l+'pulsethreshold1209',l+'pulseseed1209']:
        d=load(name)
        f=load(l+'pulsefixed1209' if name.startswith(l) else s+'fixed')
        h=lambda x:x['rows'][-1]['readings'][-1]['H']
        r=d['rows'];sq=[];mom=[]
        for a,b in zip(r,r[1:]):
            u=a['readings'][-1];v=b['readings'][0]
            assert u['t']==v['t']
            sq.append(1-(v['norm']/u['norm'])**2)
            mom.append(1-v['kinetic']/u['kinetic'])
        diff=h(d)/h(f)-1
        result=dict(degree=31 if name.startswith(l) else 29,seed=d['seed'],rule=d['rule'],H=h(d),reference=h(f),difference=diff,
            field_record=sq,momentum_record=mom,positions=sum(a['sites'] for a in r[1:]),final=r[-1]['sites'])
        if d['spectrum']:
            sm=d['spectrum']['smooth']/f['spectrum']['smooth']-1
            hi=(d['spectrum']['fast']-f['spectrum']['fast'])/h(f)
            assert abs(diff-sm*f['spectrum']['smooth']/h(f)-hi)<1.e-9
            result.update(smooth_error=sm,extra_fast=hi)
        yield result
def planes():
    for t,x in [(1208,c),(1209,l)]:
        for r in ['threshold','seed']:
            d=load(x+'plane'+r+str(t))
            yield dict(seed=t,rule=r,endpoint=d['rows'][-1]['error'],peak=d['peak'])
if __name__=='__main__':
    for row in list(pulse_scores())+list(planes()): print(row)
    for key in ['checks_20261226_134031_933815','packets_20261226_134053_279821']:
        data=load(key+'/threshold')+load(key+'/seed')
        print({k:max(r[k] for r in data) for k in data[0]})
    for k in ['threshold','seed']:
        p=load('polar_20261226_133031_230839/'+k)
        print(p['cut']['op_delta'],p['cut']['max'],p['polar']['modes'][1])
