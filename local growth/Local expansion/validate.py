"""Read-only checks of the saved trajectory claims."""
from compare import *
for tag in ['pilot/n9','pilot/n15','screen/n21','large/n29','accel/accel29','accel/accel30','screen/low']:
    d=get(tag);x=d['rows'][0];y=d['rows'][-1];goal=math.sqrt(d['vac']/3)
    assert math.hypot(y['h']-goal,y['hsd'])<.05*goal
    assert y['hsd']<x['hsd']/10
for tag in ['screen/independent','screen/unlinked']:
    assert get(tag)['rows'][-1]['hsd']<get('pilot/n9')['rows'][-1]['hsd']
    assert get(tag)['rows'][-1]['logsd']>get('pilot/n9')['rows'][-1]['logsd']
for case,control in [('accel/accel29','large/n29'),('accel/accel30','accel/live30')]:
    a=checks(get(case));b=checks(get('large/same'));c=checks(get(control))
    assert max(a[9:11])<.05
    assert all(abs(a[j]/b[j]-1)<.15 for j in [6,7]) and a[11]<c[11]
for tag in ['repeat/w7vac3','repeat/w9vac3']:
    d=get(tag);reset=d['reset']
    assert reset['force']<1.e-10 and reset['volume']<1.e-12
    assert not any(q['possible'] for q in d['early'])
    assert d['rows'][-1]['sites']==729*d['rows'][0]['sites']
assert max(q['errors'][2] for q in get('control/reference'))<6e-6
assert abs(checks(get('control/half_dt'))[10]-checks(get('control/same_dt'))[10])<2e-5
print('Archived checks passed. These are reduced-model diagnostics.')
