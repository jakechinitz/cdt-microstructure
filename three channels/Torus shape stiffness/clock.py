"""Read only the completed 32k r=3 sphere fits. No simulation or torus response."""
from pathlib import Path
import json,math,hashlib
p=Path('C:/cdt_phase_test/ordinary3_Grown32k01/score_20261231_014014_954857')
f=p/'results.json'
digest=hashlib.sha256(f.read_bytes()).hexdigest()
assert digest=='30e93d68138a6399d99d28020c0e9b1b8ae543b8bf2d0ccde4fa788fcc7ae5e4'
pi=math.pi
c3=math.sqrt(2)/12
A=16*math.log(2)/math.sqrt(3)
B=A*c3/(128*pi)
fits=json.loads(f.read_bytes())['branches']
rows=[]
for tag in ['web1','web2']:
    g=fits[tag]['gravity'];assert g['excluded']==[]
    b=g['corrected'];a=json.loads((p/tag/'match.json').read_bytes())['result']
    s=b['s0t'];ds=b['s0t_err'];k=b['k1']
    def x4(alpha):
        c4=(math.sqrt(8*alpha-3)+a['xi']*math.sqrt(12*alpha-7))/96
        return (3*c4/(8*pi*pi))**.25/s
    x=(3*c3/(16*pi*pi))**(1/3)*s**(-4/3)
    sig=4*ds/(3*s)
    assert abs(x4(1)-b['ctau_over_a'])<1e-12 and abs(x-b['ctau3_over_a'])<1e-12
    assert abs(A*c3/(24*pi*k*x)-g['R'])<1e-10
    assert abs(B/x-(3/16)*g['R']*k)<1e-10
    rows.append(dict(parent=tag,s=s,err_s=ds,x3=x,err_x=x*sig,log_error=sig,cH=B/x,err_cH=B/x*sig,aux_x1=x4(1),aux_x7=x4(7),
                     central_acceptance=[B/x/1.25,B/x/.8],interval_if_zero_fit_error=[B/x*math.exp(1.96*sig)/1.25,B/x*math.exp(-1.96*sig)/.8]))
avg=math.sqrt(math.prod(x['x3'] for x in rows))
spread=.5*abs(math.log(rows[0]['x3']/rows[1]['x3']))
pooled=max(spread,.5*math.hypot(*(x['log_error'] for x in rows)))
result=dict(source=digest,a2_per_G0=A,scale=B,at_365=B/.365,rows=rows,pooled=dict(x=avg,cH=B/avg,log_error=pooled,range95=[B/avg*math.exp(d*1.96*pooled) for d in (-1,1)]))
text=json.dumps(result,indent=2)+'\n'
print(text)
dest=Path(__file__).with_name('clock.json')
if dest.exists():assert dest.read_bytes()==text.encode()
else:
    with dest.open('xb') as out:out.write(text.encode())
