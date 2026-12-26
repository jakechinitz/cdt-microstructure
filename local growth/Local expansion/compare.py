from pathlib import Path
import json,math
base=Path(__file__).resolve().parent
sources=dict(pilot='pilot_20261226_140041_206133',screen='screen_20261226_140202_342544',
    large='larger_20261226_140304_814788',match='match_20261226_140426_806385',control='controls_20261226_140618_270540',
    accel='accel_20261226_140646_703836',repeat='repeat_20261226_141010_215228')
def get(key):
    s,file=key.split('/')
    return json.loads((base/sources[s]/(file+'.json')).read_text())
def checks(d):
    a=d['rows'];b=a[-1];j=d['jumps']
    return [b['scale'],b['h'],b['hsd'],b['logsd'],b['constraint'],b['momentum'],a[3]['curvature'],a[4]['curvature'],b['curvature'],
        max((r.get('wave',0) for r in a)),b.get('wave',0),sum(abs(r['dE']) for r in j),
        max((abs(r['dV']) for r in j),default=0.),b['sites'],max(r['constraint'] for r in a)]
if __name__=='__main__':
    print('case scale meanH sigmaH sigmaLog constraint momentum R.75 R1 Rend maxWave finalWave |Ejump| max|Vjump| sites maxConstraint')
    for key in sources:
        for f in sorted((base/sources[key]).glob('*.json')):
            d=get(key+'/'+f.stem)
            if isinstance(d,dict) and 'rows' in d:
                print(key+'/'+f.stem,*('%.6g'%x for x in checks(d)))
    for tag in ['large/n29','screen/zero','screen/low']:
        d=get(tag)
        print(tag,'t, cube root of site ratio, scale')
        for r in d['rows']:
            if r['t']<=1.5 or r['t']%1==0:print(r['t'],round((r['sites']/d['rows'][0]['sites'])**(1/3),4),round(r['scale'],4))
