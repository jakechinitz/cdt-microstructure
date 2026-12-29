"""Recalculate feedback from the raw counts. Write frozen inputs once, without running them."""
from clearance import *
def verify():
    q=read(base/'calibration_design.json')
    check(q['engine']==d.signature() and all(d.sha(base/p)==h for p,h in q['hashes'].items()),'design digest')
    p=base/'blocks.jsonl';c=read(base/'calibration_result.json')
    check(d.sha(p)==c['log_digest'],'block hashes')
    z=[json.loads(line) for line in p.read_text().splitlines()]
    check([b['end'] for b in z]==list(range(40,3201,40)),'continuity')
    check([b['end'] for b in z if b['audit']]==list(range(400,3201,400)),'incomplete audits')
    x=np.array([b['observations'] for b in z]);a=np.array([b['applied'] for b in z])
    check(x.shape==(80,2,40,3) and a.shape==(80,2),'layout')
    r=x[:59,:,-20:,0].mean(2)-16000
    expect=d.CP[2]+np.cumsum(np.vstack([np.zeros(2),r])*.001,axis=0)
    check(np.max(np.abs(a[:60]-expect))<1e-11,'feedback formula')
    k=math.fsum(a[20:60].flat)/80
    check(abs(k-c['frozen_k4'])<1e-12 and (a[60:]==c['frozen_k4']).all(),'freeze')
    h=x[60:].transpose(1,0,2,3).reshape(2,800,3)
    half=h.reshape(2,2,400,3).mean(2)
    check(np.allclose(half,c['holdout_halves_N41_N32_N0']),'validation data')
    ok=bool(np.max(np.abs(h[:,:,0].mean(1)-16000))<=40 and np.max(np.abs(half[:,:,0]-16000))<=80)
    check(c['ok']==ok and ok,'volume validation failed')
    print('Applied k4 average by phase and mesh',a[20:60].reshape(4,10,2).mean(1))
    print('Calibration last 400',a[50:60].mean(),'holdout means',h[:,:,0].mean(1),'halves',half)
    print('Non-overlapping 100-sweep batch standard errors',h[:,:,0].reshape(2,8,100).mean(2).std(1,ddof=1)/math.sqrt(8))
    inputs=read(base/'meshes.json')
    for b in inputs:
        check(d.sha(base/b['file'])==b['sha256'],'seed file')
    cfg=dict(starts=inputs,engine=d.signature(),k4_source=d.sha(base/'calibration_result.json'),cp=c['cp'],attempts=112640,
             sweeps_per_epoch=4,period=40,seeds=[43016171,43016399],lams=[0.,0.],swaps=False,
             feedback=False,calibration_only=True)
    check(not set(cfg['seeds']).intersection(q['pilot_seeds']),'fresh streams')
    dest=base/'frozen16.json'
    if dest.exists():check(read(dest)==cfg,'configuration changed')
    else:d.write(dest,cfg)
    return cfg
if __name__=='__main__':print(verify()['cp'])
