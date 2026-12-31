"""Read-only width companion. Writes separate reports here and never to production."""
from width_profiles import *
import time
def compare():
    rows=list(map(json.loads,open('width_stages.jsonl')))
    assert len(rows)==8 and rows[-1]['end']==800000
    z=[np.load('surrogate_%s_800000.npz'%s) for s in ['flat','peaked']]
    end=np.concatenate([x['width'] for x in z])
    paths=np.concatenate([x['tracks'] for x in z])
    assert np.allclose(paths[:,-1],end,atol=1e-9)
    for data in z:
        assert max(abs(fw(a)-b) for a,b in zip(data['volumes'],data['width']))<1e-9
    def summary(x):
        return dict(mean=x.mean(),sd=x.std(ddof=1),q=np.percentile(x,[5,50,95]).tolist())
    return dict(rows=rows,end=summary(end),trace=summary(paths),averages=summary(paths.mean(1)),
        group1=summary(paths[:512]),group2=summary(paths[512:]),within=np.mean(paths.std(axis=1,ddof=1)),
        spread_by_chain=np.percentile(paths.std(axis=1,ddof=1),[5,50,95]).tolist(),
        mean_se=paths.mean(1).std(ddof=1)/np.sqrt(len(paths)))
def interval(x):return '%.2f–%.2f'%(x['q'][0],x['q'][2])
def fmt(x):
    return 'unavailable' if x is None else '%.3f'%x
def main(final):
    data=read(Path('actual_width_check.json'))
    model=compare();s=model['trace']
    if final:
        src=next(home.glob('score_*/results.json')); score=read(src)
        assert score['locked']==hashlib.sha256(Path('PRELAUNCH.json').read_bytes()).hexdigest()
        w=load(home/'measurement',100000,200000,200)
        obs=[actual(w,j) for j in range(2)]
    else:obs=data['settle']
    parent_score=read(next(parent.glob('score_*/results.json')))
    prefix='WIDTH_MEASUREMENT' if final else 'WIDTH_SETTLING'
    interval_label='measurement sweeps 100,200–200,000' if final else 'settling sweeps 140,200–240,000'
    lines=['# Width of the 32k pair','',interval_label.capitalize()+' · 500 profiles per web at 200-sweep spacing.',
           '', '**The fitted range describes a single volume profile.** A 100k-sweep average has a different distribution. All comparisons here are descriptive. Only the existing scorer supplies marks.',
           '', '| Web | 16k vertex mean | × 2^(1/4) | 32k vertex mean | Growth factor | 32k volume mean | 32k volume snapshots, 5th–95th |',
           '|---|---:|---:|---:|---:|---:|---:|']
    for j,x in enumerate(obs):
        b=data['parent'][j]['nv']['mean']; name='web%d'%(j+1)
        assert abs(parent_score['branches'][name]['shape']['est']['width'][0]-b)<1e-9
        if final:
            shape=score['branches'][name]['shape']
            if 'est' in shape:assert abs(shape['est']['width'][0]-x['nv']['mean'])<1e-9
        lines.append('| %d | %.2f | %.2f | %.2f | %.3f | %.2f | %s |'%(j+1,b,b*2**.25,x['nv']['mean'],x['nv']['mean']/b,x['V']['mean'],interval(x['V'])))
    lines+=['','Vertex count is the locked half-height width diagnostic. The surrogate uses spatial volume. Both subtract the minimum and interpolate the two half-height crossings around the maximum. The fitted cosine width used for gravity is a separate quantity.',
            '','## What happened within each web?','','| Observable | First 20k | Second | Third | Fourth | Last 20k | SD across snapshots |','|---|---:|---:|---:|---:|---:|---:|']
    for j,x in enumerate(obs,1):
        for label in ('nv','V'):
            v=x[label];lines+=['| Web %d, %s | '%(j,'vertices' if label=='nv' else 'volume')+' | '.join('%.2f'%t for t in v['blocks']+[v['sd']])+' |']
    lines+=['','The vertex means differ by %.2f layers. The average of the two means is %.2f. An average can conceal disagreement.'%(abs(obs[0]['nv']['mean']-obs[1]['nv']['mean']),np.mean([o['nv']['mean'] for o in obs]))]
    if final:
        lines+=['','## Original results','','| Web | Pass | L | Gravity estimate | Exclusions |','|---|---|---:|---:|---|']
        for i,g in score['branches'].items():
            lines+=['| '+i+' | '+str(g['passes'])+' | '+fmt(g['shape'].get('stutter',{}).get('L'))+' | '+fmt(g['gravity'].get('R'))+' | '+(', '.join(g['gravity']['excluded']) or 'none')+' |']
        lines+=['','An excluded gravity estimate has no verdict. Original between-start flags include '+(', '.join(score['agreement_flags']) or 'none')+'. Source file '+str(src)+'.']
    else:lines+=['','The 32k pair is settling. The old 16k gravity exclusions still apply.']
    lines+=['','## Replicating the fitted volume model','',
            'Both starts use 512 independent copies, 40 continuous layer volumes, fixed total 32,000 and a lower bound of 12 per layer. The supplied pooled coefficients are 0.03859505636 for the squared-difference term and 0.8748805843 for the cube-root term. The log term is zero. No known width is used in acceptance. The peaked initial condition uses Claude’s cosine profile. The flat start has equal volumes. The implementation uses new random streams.',
            '', '| Initial profile | Attempted transfers per copy | Mean | SD | Snapshot 5th–95th |','|---|---:|---:|---:|---:|']
    for x in model['rows']:
        u=x['snap'];lines+=['| %s | %s | %.2f | %.2f | %s |'%(x['start'],format(x['end'],','),u['mean'],u['sd'],interval(u))]
    lines+=['','Across the 1,024 endpoints the snapshot interval is '+interval(model['end'])+'. The last 400,000 proposals sampled every 800 attempts give %.2f ± %.2f (mean ± snapshot SD), 5th–95th %s.'%(s['mean'],s['sd'],interval(s)),
            '','The 500-observation means from the reduced chains span '+interval(model['averages'])+' at the same percentiles. This illustrates the effect of averaging. There is no calibrated mapping between a transfer and an ordinary web sweep. Neither interval supplies a pass band for the real mean. Samples in a given chain share history. Each real snapshot SD also includes any drift.',
            '','## Sensitivity and limits','',
            'An independent conditional fit on settling sweeps 120,400–240,000 integrates each transfer over its full allowed interval using Gauss–Legendre quadrature. The model is fitted to the histories it describes. It omits geometry at fixed volume. Neither the fitted spread nor the coefficient check independently predicts a physical value of gravity.',
            '', '| Fits | Γ | μ/Γ |','|---|---:|---:|']
    for label,item in zip(['Web 1','Web 2','Pooled, 128 nodes','Pooled, 192 nodes'],data['fits']):
        lines+=['| %s | %.2f | %.3f |'%(label,item['Gamma'],item['m'])]
    lines+=['','For a historical check on the same vertex-width convention, the last 140k of the M64 and R64 logs scale to %.2f and %.2f layers using the fourth-root assumption. The H1–H4 values are %s. These use sparse archived readings on 80 layers and different preparation. They are references only.'%(data['prior']['M64']['scaled'],data['prior']['R64']['scaled'],', '.join('%.2f'%data['prior']['H'+str(i)]['scaled'] for i in range(1,5))),
            '','[Analysis plan](WIDTH_REPLICATION_PLAN.md) · [Surrogate code](width_surrogate.py) · [Profile checks](width_profiles.py) · [Data]('+prefix+'.json)']
    with open(prefix+'.json','x') as f:json.dump(dict(phase=interval_label,observed=obs,model=model),f,indent=1)
    with open(prefix+'.md','x',encoding='utf8') as f:f.write('\n'.join(lines)+'\n')
    print(prefix,model['end'],s,model['averages'],flush=True)
def watch():
    pid=read(home/'launch.json')['pid'];deadline=time.monotonic()+86400
    print('Waiting for original locked results from',pid,flush=True)
    while time.monotonic()<deadline:
        f=next(home.glob('score_*/results.json'),None)
        if f and (home/'complete.json').exists():
            try:read(f)
            except json.JSONDecodeError:time.sleep(3);continue
            main(True);return
        if not psutil.pid_exists(pid):print('Scoring incomplete',flush=True);return
        time.sleep(120)
    print('24 hour limit',flush=True)
if __name__=='__main__':
    if sys.argv[1:]==['watch']:watch()
    elif sys.argv[1:]==['settling']:main(False)
    elif sys.argv[1:]==['final']:main(True)
