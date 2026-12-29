"""Run with python -B score_grown32.py --self-test or --score. No sampler writes.
Real mode refuses to open profiles until both branches are complete.
Synthetic fixtures and results are retained in new, separately named folders.
"""
from pathlib import Path
import os, sys, json, datetime, math, hashlib, subprocess
sys.dont_write_bytecode = True
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
F=Path(__file__).resolve().parent
HOME=F.parents[2]
E=HOME/'02 Research/Boundary growth 2026-12-25/R5 200k/Exchange/Fresh16k'
ROOT=Path('C:/cdt_phase_test')
G=ROOT/'ordinary5_Grown32k01'
LOCK=F/'RULE_R5_ADDENDUM_2_GROWN32_GRAVITY.lock.json'
CODE=F/'GROWN32_SCORER_LOCK.json'
NAMES=('fresh16171','fresh16399')
C=(16*math.log(2)/math.sqrt(3))/(186624*math.pi)**(1/3)

def verify(ok,msg):
    if not ok: raise ValueError(msg)

def sha(p):
    with p.open('rb') as f:
        h=hashlib.sha256()
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
        return h.hexdigest()

def read(p): return json.loads(p.read_bytes())

def clean(x):
    if isinstance(x,np.generic): return clean(x.item())
    if isinstance(x,dict): return {k:clean(y) for k,y in x.items()}
    if isinstance(x,(list,tuple,np.ndarray)): return [clean(y) for y in x]
    if isinstance(x,float) and not math.isfinite(x): return None
    return x

def save(path,obj):
    with path.open('x') as f: json.dump(clean(obj),f,indent=2,allow_nan=False)

def check_manifest(p):
    for s,h in read(p)['sha256'].items(): verify(sha(HOME/s)==h,'Hash changed: '+s)

def verify_frame(rec,n,k):
    verify(rec['sweeps']==n and rec['k4']==k and rec['targets']==[32000]*4,'schedule')
    a=np.asarray(rec['counts'])
    verify(a.shape==(4,2,2) and np.all(a>0) and np.all(abs(a[:,:,0]-32000)<1280),'counts')
    stats=np.asarray(rec['stats'])
    verify(stats.shape==(2,7,3) and np.all(stats.sum((1,2))==225280),'attempts')
    verify(len(rec['slots'])==2,'slots')
    for j,x in enumerate(rec['slots']):
        verify(x['id']==j and a[-1,j].tolist()==[x['N41'],x['N32']],'identity or size')
        verify(all(len(x[t])==40 for t in ('V','nv','O')) and sum(x['nv'])==x['N0']
               and sum(x['V'])==x['N41'] and x['N4']==x['N41']+x['N32'],'profile')

def audit():
    import grow_fresh32 as grow
    D=read(G/'design.json')
    verify([s['seed'] for s in D['starts']]==[16171,16399] and D['lams']==[0,0]
           and D['fixed']==list(grow.FIXED) and D['period']==40,'design')
    m=G/'measurement'
    files=[G/'complete.json',G/'design.json',m/'profiles.jsonl',Path(D['source'])/'verified.json']
    end=read(files[0])
    verify(end['fixed']==D['fixed'] and end['source']==sha(files[-1])==D['source_digest']
           and end['end']==200000,'pair completion')
    last=read(files[-1])
    for phase,limit in D['schedule']:
        p=G/phase
        c=read(p/'complete.json')
        a=read(p/'block_00000000/verified.json')
        verify(all(a[k]==last[k] for k in ('items','streams','random','signature')),'handoff '+phase)
        final=p/('block_%08d'%limit)
        last=read(final/'verified.json')
        verify(c['end']==last['epoch']==limit and c['endpoint']==sha(final/'verified.json')
               and last['signature']==D['signature'] and len(last['items'])==2,'checkpoint '+phase)
        for item in last['items']:
            verify(sha(final/item['file'])==item['sha256'],'checkpoint data')
        for k in ('gates','long'):
            verify(sha(p/(k+'.jsonl'))==c[k],'monitor '+phase)
        files.extend([p/'complete.json',final/'verified.json'])
    verify(c['endpoint']==end['last'],'terminal digest')
    history={b:[] for b in (5000,20000)}
    buf={b:[] for b in history}
    frames=[[],[]]
    digest=sha(files[2])
    n=0
    with files[2].open() as stream:
        for line in stream:
            n+=4
            rec=json.loads(line)
            verify_frame(rec,n,D['fixed'][2])
            for b,h in history.items():
                buf[b].extend(rec['counts'])
                if n%b==0:
                    h.append(grow.monitoring(buf[b],n,h[-1] if h else None))
                    buf[b]=[]
            if n>100000 and n%200==0:
                for j,x in enumerate(rec['slots']): frames[j].append(dict(since=n,**x))
    verify(n==200000 and rec['slots']==[x['state'] for x in last['items']],'terminal frame')
    verify(sha(files[2])==digest,'profile changed during audit')
    for b,k in ((5000,'gates'),(20000,'long')):
        verify(history[b]==[json.loads(l) for l in (m/(k+'.jsonl')).read_text().splitlines()],'monitor reconstruction')
    return frames,{str(p):sha(p) for p in files},history

def ratio(t):
    s,k=t['s0t'],t['k1']
    verify(all(math.isfinite(x) and x>0 for x in (s,k)),'invalid s0t or stiffness')
    return C*s**(4/3)/k

def exclusions(r,zs):
    bad=[]
    if not 0<=r['fit_rms_rel']<=.05: bad.append('profile RMS')
    if not 2.5<=r['w']<=5: bad.append('width outside [2.5,5]')
    for k,z in zs.items():
        if not abs(z)<=3: bad.append('half comparison '+k)
    return bad

def pool(rows):
    good={n:v for n,v in rows.items() if not v['excluded']}
    if not good: return dict(eligible=[],decision='NOT EVALUATED')
    log=[math.log(v['R']) for v in good.values()]
    m=len(log)
    x=sum(log)/m
    sp=math.sqrt(sum(v['sigma_lnR']**2 for v in good.values()))/m
    ss=math.sqrt(sum((a-x)**2 for a in log)/(m-1))/math.sqrt(m) if m>1 else 0.
    err=max(sp,ss)
    y=math.exp(x)
    verdict=('AGREE' if .8<=y<=1.25 else
             'DISAGREE' if abs(x)-2*err>math.log(1.25) else 'UNDETERMINED')
    return dict(eligible=list(good),single_branch_only=m==1,ratio=y,propagated=sp,
                spread=ss,sigma_lnR=err,decision=verdict)

def score(d,w):
    import verdict as V
    verify([x['since'] for x in w]==list(range(100200,200001,200)),'sampling')
    d.mkdir()
    p=d/'profile.jsonl'
    with p.open('x') as f:
        for x in w:
            print(json.dumps(dict(sw=x['since'],prof=x['V'],n41=x['N41'],n32=x['N32'])),file=f)
    result=dict(excluded=[],input_sha256=sha(p))
    bad=result['excluded']
    try:
        with (d/'estimator.log').open('x') as f:
            q=subprocess.run([sys.executable,'-B',V.M.__file__,str(p),'--skip','0','--json',str(d/'match.json')],
                             stdout=f,stderr=subprocess.STDOUT)
        if q.returncode:
            log=(d/'estimator.log').read_text(errors='replace')
            if not any(k in log for k in ('LinAlgError','ValueError','ZeroDivisionError','FloatingPointError','RuntimeError','OverflowError')):
                raise RuntimeError('Estimator error. Withhold pair pending review of '+str(d))
            bad.append('fit failed, see estimator.log')
            return result
        r=read(d/'match.json')['result']
        verify(r['samples']==500,'estimator cadence')
        result.update(w=r['w'],fit_rms_rel=r['fit_rms_rel'],corrected=r.get('corrected'))
        bad.extend(exclusions(r,{}))
        try:
            c=r.get('corrected',{})
            if c:
                result['R']=ratio(c)
                verify(all(math.isfinite(c[k]) and c[k]>=0 for k in ('s0t_err','k1_err')),'invalid errors')
                result['sigma_lnR']=math.hypot((4/3)*c['s0t_err']/c['s0t'],c['k1_err']/c['k1'])
            else: bad.append('missing correction')
        except (ValueError,ArithmeticError) as ex: bad.append(str(ex))
        _,P,n41,n32=V.M.load(str(p),0,1)
        hw=r['half_window']
        result['uncorrected_batches']=[]
        for j in range(0,500,125):
            try:
                sl=slice(j,j+125)
                pc,frac=V.M.centre(P[sl],hw)
                b,_,_=V.M.analyse(pc,frac,n41[sl],n32[sl],.6,1.)
                v=ratio(b)
            except (ArithmeticError,ValueError,np.linalg.LinAlgError,RuntimeError) as ex:
                v={'unavailable':str(ex)}
            result['uncorrected_batches'].append(v)
        halves=V.halves(str(d),0,hw)
        result['halves']=halves
        (a,ea),(b,eb)=halves
        for j,t in enumerate((r,a,b)):
            if not (math.isfinite(t['k1']) and t['k1']>0): bad.append('invalid stiffness, full/first/second index '+str(j))
        zs={}
        for k in ('s0t','k1','xi'):
            if not all(math.isfinite(t[k]) for t in (a,b,ea,eb)): bad.append('nonfinite '+k)
            zs[k]=V.z(a[k],ea[k],b[k],eb[k])
            if not abs(zs[k])<=3: bad.append('half comparison '+k)
        result['z']=zs
    except (ArithmeticError,ValueError,np.linalg.LinAlgError) as ex:
        bad.append('numerical failure '+str(ex))
    return result

def fixture(out):
    import verdict as V
    for w,r,z,ok in [(2.5,.05,3,True),(5,.05,-3,True),(5.00001,.05,0,False),
                     (2.49999,0.,0,False),(4,.05001,0,False),(4,.01,3.01,False),(4,0.,math.inf,False)]:
        verify((not exclusions(dict(w=w,fit_rms_rel=r),dict(k1=z)))==ok,'gate test')
    for x,s,expected in [(.80,.01,'AGREE'),(1.25,.01,'AGREE'),(1.26,.1,'UNDETERMINED'),(.5,.01,'DISAGREE')]:
        verify(pool({'x':dict(R=x,sigma_lnR=s,excluded=[])})['decision']==expected,'pool boundary')
    verify(pool({'a':dict(excluded=['width'])})['decision']=='NOT EVALUATED','no eligible')
    q=pool({i:dict(R=x,sigma_lnR=.01,excluded=[]) for i,x in enumerate([.5,2.])})
    verify(q['ratio']==1 and math.isclose(q['sigma_lnR'],math.log(2)),'log pooling')
    rng=np.random.default_rng(20261229)
    profiles=V.M.synthetic(40,2600,4.5,.03,.001,500,rng)
    w=[]
    for j,t in enumerate(profiles):
        v=(2*np.maximum(5,np.rint(t))).astype(int).tolist()
        w.append(dict(since=100200+200*j,V=v,N41=sum(v),N32=int(.72*sum(v)+rng.normal(0,150))))
    result=score(out/'synthetic',w)
    save(out/'synthetic_diagnostics.json',result)
    verify('sigma_lnR' in result and len(result['z'])==3 and
           all(isinstance(t,float) for t in result['uncorrected_batches']),'synthetic pipeline')
    verify(abs(result['w']-4.5)<.1,'synthetic width')
    print('PASS synthetic data only. Recovered width',result['w'],'of 4.5. Outputs',out)

def main():
    verify(sys.argv[1:] in (['--score'],['--self-test']),'choose --score or --self-test')
    test=sys.argv[1]=='--self-test'
    if not test and not (G/'complete.json').is_file():
        print('Pending. No measurement profiles opened.')
        return
    check_manifest(LOCK)
    if not test or CODE.is_file(): check_manifest(CODE)
    sys.path[:0]=[str(ROOT/'match'),str(E)]
    now=datetime.datetime.now().astimezone()
    out=F/(('SYNTHETIC_ONLY_' if test else 'SECONDARY_GRAVITY_')+now.strftime('%Y%m%d_%H%M%S_%f'))
    if test:
        out.mkdir()
        return fixture(out)
    frames,inputs,history=audit()
    import read_pair16_v2 as S
    out.mkdir()
    flags={b:[x['end'] for x in seq if not x['volume_ok'] or any(not a['ok'] for a in x['inner']+x['between'])]
           for b,seq in history.items()}
    rows={}
    shape={}
    for name,w in zip(NAMES,frames):
        rows[name]=score(out/name,w)
        try:
            obj=S.interpret(w)
            for key in ('inside','compatible'): obj.pop(key)
            shape[name]=obj
        except (ValueError,ArithmeticError) as ex: shape[name]={'unavailable':str(ex)}
    mismatch=[k for k in ('width','point','layer') if all('est' in t for t in shape.values())
              and not S.agree(*(v['est'][k] for v in shape.values()))]
    report=dict(secondary_only=True,analysis_time=now.isoformat(),inputs=inputs,rule_lock=sha(LOCK),
                code_lock=sha(CODE),rows=rows,gravity=pool(rows),shape=shape,disagreement=mismatch,
                monitor_flags=flags,monitors=history,scaling='Inconclusive given 16k parent checks',
                caution='Long correlations can understate errors. Check all flags separately. No de Sitter verdict.')
    save(out/'secondary.json',report)
    print(out)
    print(json.dumps(clean({k:v for k,v in report.items() if k not in ('monitors','inputs','rows')}),indent=2))
    for k,v in rows.items(): print(k,'R',v.get('R'),'Exclusions',v['excluded'])

if __name__=='__main__': main()
