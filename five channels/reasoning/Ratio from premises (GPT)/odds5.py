"""Evaluate the 2->8 kernel at the saved starts. No Monte Carlo steps."""
from r5_dictionary import *
import math
from collections import defaultdict,Counter
folder=home/'r5_staged'
out={}
for a in ('C15','C40'):
    cfg=json.loads((folder/(a+'.pilot.template.json')).read_text())
    b=json.loads(Path(cfg['input']).read_text())
    vt={int(i):v for i,v in b['vtime'].items()}
    star=defaultdict(list)
    for i,f in b['pent'].items():
        t,c=Counter(vt[j] for j in f).most_common(1)[0]
        if c!=4:continue
        k=next(j for j in f if vt[j]!=t)
        star[tuple(sorted(set(f)-{k}))].append((i,k,(vt[k]-t)%80))
    for g,z in star.items():
        assert sorted(v[2] for v in z)==[1,79]
        for i,k,_ in z:assert set(b['pent'][i])==set(g)|{k}
    A=2*len(star);M=len(b['pent']);n=len(vt)
    u=cfg['couplings'];Q=math.log(5*M/(2*(n+1)))
    def calc28(k0,k4):
        ds=-k0+6*k4+u['eps']*(12*(A-u['target_N41'])+36)
        return min(1,math.exp(Q-ds))
    P=calc28(u['k0'],u['k4'])
    assert abs(P-calc28(float(calc(3)['k0']),.923))<1.e-12
    # Compare temporal 2->4 for valid time edge creation. Delta N0=Delta A=0.
    P24=M/(M+2)*math.exp(-2*u['k4'])
    out[a]=dict(eligible28=len(star),coin28_given_valid=P,p28_per_attempt_before_final_filters=P*A/(35*M),
                coin24_if_plus_two_B=P24,relative_to_reference_24=math.exp(-2*(u['k4']-.923)))
    print(a,out[a])
put(folder/'local_odds.json',json.dumps(out,indent=1))
