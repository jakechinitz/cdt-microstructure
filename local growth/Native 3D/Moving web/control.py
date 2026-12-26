"""Gated large-scale control only. The unrefined finite web remains excluded."""
from gate import *
import argparse

def angular_sample(z,length,vac,n):
    fields=[]
    for m in (n,2*n):
        w=Both(m,length)
        g,v=sample(z[:2],m)
        x=w.energy_field(g,v)+vac
        y=inv(w.energy_field(inv(g),inv(v)))+vac
        fields.append((x+y)/2)
    return abs((4*fields[1][::2,::2,::2]-fields[0])/3).max(),abs(x).max()

def run(out,n,pattern,sub,vac):
    c=Control(.5)
    state=init(seed(n,.5,vac,.035,pattern))
    tag=f'n{n}_p{pattern}_s{sub}_L{vac}'
    rows=[]
    start_time=time.perf_counter()
    for j in range(22):
        if j:
            for _ in range(5*sub):state=step(state,c,vac,.01/sub)
        rec=c.readings(state[:2],vac)
        lapse,shift=clock(state)
        rec.update(t=.05*j,lapse_min=lapse.min(),lapse_max=lapse.max(),shift_max=np.linalg.norm(shift,axis=-1).max())
        if j in (0,5,10,15,18,21):
            rec['angle'],rec['raw']=angular_sample(state,.5,vac,16 if n==17 else 20)
        rows.append(rec)
        if max(rec['energy'],rec['momentum'])>.05 or lapse.min()<=0:break
    tail=rows[18:]
    essential=max(max(r['energy'],r['momentum'],r.get('angle',0.)) for r in rows)
    eligible=len(rows)==22 and essential<.001 and max(x['max_spacing'] for x in rows)<=.1
    marks=bool(eligible and vac==3 and all(max(abs(x['min_rate']-1),abs(x['max_rate']-1))<.01 and x['curvature_rms']<.05 and x['curvature_peak']<.1 for x in tail)
         and tail[-1]['max_shear']<rows[0]['max_shear'])
    summary=dict(n=n,pattern=pattern,step=.01/sub,vac=vac,seconds=time.perf_counter()-start_time,peak=essential,
            eligible=eligible,marks=marks,t=rows[-1]['t'],curvature=rows[-1]['curvature_peak'],rate=rows[-1]['mean_rate'])
    print(tag,summary,flush=True)
    write(out/(tag+'.json'),dict(summary=summary,rows=rows))
    np.save(out/(tag+'.npy'),state)
    return summary
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('gate',type=Path)
    arg=ap.parse_args()
    result=json.loads((arg.gate/'gate.json').read_text())
    if not result['control'] or result['finite']:raise SystemExit('Hold. Metric-control gate did not clear.')
    fastsetup()
    out=folder/('control_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    print(out,flush=True)
    summary=[]
    for p in (0,1):
        for n,sub in ((17,1),(21,1),(17,2)):
            summary.append(run(out,n,p,sub,3))
    summary.append(run(out,17,1,1,0))
    write(out/'results.json',summary)
