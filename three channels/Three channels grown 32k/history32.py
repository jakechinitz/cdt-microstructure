"""Read-only context for the locked pair. Never imports the production launcher."""
import os,sys,json,hashlib,time,csv,statistics,psutil
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
sys.dont_write_bytecode=True
sys.path.insert(0,'C:/cdt_phase_test/anchor_128k_2026-12-17/tools')
import read_71_a4_revised as rule
home=Path('C:/cdt_phase_test/ordinary3_Grown32k01')
def read(p):return json.loads(p.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def collect(phase,end):
    folder=home/phase
    prof=folder/'profiles.jsonl'
    if (folder/'complete.json').exists():
        assert read(folder/'complete.json')['profiles']==sha(prof)
    out=[[],[]]
    with prof.open('rb') as f:
        for n,line in enumerate(f,1):
            t=n*4
            if t>end:break
            if t%200:continue
            assert line.endswith(b'\n')
            z=json.loads(line)
            assert z['sweeps']==t and len(z['slots'])==2
            if t%1000==0:
                cp=read(folder/('block_%08d'%t)/'verified.json')
                assert cp['epoch']==t and z['slots']==[q['state'] for q in cp['items']]
            for i,v in enumerate(z['slots']):
                assert v['id']==i and len(v['O'])==len(v['nv'])==40
                out[i].append(dict(since=t,**v))
    assert all(len(x)*200==end for x in out)
    return out
def local(w,phase,lo,hi,kind):
    x=[v for v in w if lo<v['since']<=hi]
    assert len(x)*200==hi-lo
    rec=dict(kind=kind,phase=phase,web=x[0]['id']+1,start_exclusive=lo,end=hi,profiles=len(x))
    try:m=rule.local(x,(lo+hi)//2)
    except ValueError as exc:return dict(rec,unresolved=str(exc))
    return dict(rec,**{k:m[k] for k in ('L','p','at','last','U','U2','veto')})
def calculate(final):
    a=collect('settle',300000 if final else 240000)
    b=collect('measurement',200000) if final else None
    rows=[]
    for j in range(2):
        # Claude aligned every window to the latest available 200-sweep record.
        for t in range(19000,239000,20000):
            rows.append(local(a[j],'settle',t,t+20000,'Claude239'))
        for phase,w in [('settle',a[j])]+([('measurement',b[j])] if b else []):
            for length in (20000,100000):
                for t in range(0,w[-1]['since']-length+1,length):
                    rows.append(local(w,phase,t,t+length,str(length//1000)+'k'))
    return rows
def fmt(x,nd=3):
    return '—' if x is None else f'{x:.{nd}f}'
def report(final):
    lock=read(Path('PRELAUNCH.json'))
    assert all(sha(Path(k))==v for k,v in lock['hashes'].items())
    rows=calculate(final)
    a=['# 32k local alternation history','',
       'Independent context for the two ordinary r = 3 lineages. Each 20k block uses 100 saved profiles. The locked verdict uses 500 profiles in the final 100k of measurement. Windows resetting at each phase are disjoint within a given duration. Different durations and offsets overlap. The rows remain correlated.','']
    def rselect(kind,phase,j):
        return [r for r in rows if r['web']==j and r['phase']==phase and r['kind']==kind]
    if final:
        src=next(home.glob('score_*/results.json')); official=read(src)
        assert official['locked']==sha(Path('PRELAUNCH.json'))
        a+=['## Locked results','',
            '| Web | L | Veto | Width | R estimate | Gravity exclusion | Overall pass |','|---|---:|---|---:|---:|---|---|']
        for j in (1,2):
            g=official['branches']['web'+str(j)]
            z=g['shape'].get('stutter',{});b=rselect('100k','measurement',j)[-1]
            if 'L' in z:
                assert all(b[k]==z[k] for k in ('L','p','at','last','U','U2','veto'))
            else:assert 'unresolved' in b
            a.append('| '+' | '.join(map(str,[j,fmt(z.get('L')),z.get('veto','—'),fmt(g['shape'].get('est',{}).get('width',[None])[0]),fmt(g['gravity'].get('R')),', '.join(g['gravity'].get('excluded',[])) or 'none',g['passes']]))+' |')
        a+=['','Source file '+str(src)+'. An excluded R has no gravity verdict. See the source file for all checks.','']
    else:
        a+=['**Interim through 240k settling.** The frozen measurement window is still ahead.','']
    a+=['## How much the 20k readings wander','',
        '| Phase | Web | Available | Min L | Median L | Max L | L above .135 | Moving-pattern veto |','|---|---|---:|---:|---:|---:|---:|---:|']
    for phase in ['settle']+(['measurement'] if final else []):
        for j in (1,2):
            group=rselect('20k',phase,j);vals=[u['L'] for u in group if 'L' in u]
            stats=[min(vals),statistics.median(vals),max(vals)] if vals else [None]*3
            a.append('| '+' | '.join(map(str,[phase,j,str(len(vals))+'/'+str(len(group)),*map(fmt,stats),sum(y>.135 for y in vals),sum(bool(y.get('veto')) for y in group)]))+' |')
    a+=['','L checks whether alternation found in one half of a block repeats in the other. A negative L indicates poor matching across halves. It does not establish that alternation is absent. The shuffle fraction compares the strength of the strongest local region with shuffled layer residuals. It is not the probability that the web is smooth. Layer numbers are zero-based and both endpoints included. A dagger flags the moving-pattern veto. All short readings are descriptive.','']
    for kind,title in [('100k','Matched duration, 100k blocks'),('20k','Fixed 20k blocks'),('Claude239','Claude’s 20k offsets at a 239k cutoff')]:
        a+=['## '+title,'','| Phase | Sweeps in thousands | Web 1 L | Layers | Shuffle | Web 2 L | Layers | Shuffle |','|---|---|---:|---|---:|---:|---|---:|']
        for phase in ('settle','measurement'):
            for x,y in zip(rselect(kind,phase,1),rselect(kind,phase,2),strict=True):
                parts=[phase,'%d–%d'%(x['start_exclusive']//1000,x['end']//1000)]
                for u in (x,y):
                    parts+=([fmt(u['L'])+('†' if u['veto'] else ''),'%d–%d'%(u['at'],u['last']),fmt(u['p'],4)] if 'L'in u else ['unresolved',u['unresolved'],'—'])
                a.append('| '+' | '.join(parts)+' |')
        a+=['']
    a+=['The 239k reading shifts the block boundaries by 1,000 sweeps relative to the 240k reading. These are two views of much the same data. The first 60k of settling includes volume calibration. The signed history, exact shuffle fractions, U, U2 and any missing readings are saved in the companion CSV. The locked marks and the production files are unchanged.']
    prefix='LOCAL_HISTORY_FINAL' if final else 'LOCAL_HISTORY_240K'
    with open(prefix+'.csv','x',newline='') as f:
        c=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        c.writeheader();c.writerows(rows)
    with open(prefix+'.md','x',encoding='utf8') as f:f.write('\n'.join(a)+'\n')
    print(prefix,len(rows),'readings',flush=True)
def watch():
    pid=read(home/'launch.json')['pid'];deadline=time.monotonic()+86400
    print('Waiting for locked score from',pid,flush=True)
    while time.monotonic()<deadline:
        f=next(home.glob('score_*/results.json'),None)
        if f and (home/'complete.json').exists():
            try:read(f)
            except json.JSONDecodeError:time.sleep(3);continue
            report(True);return
        if not psutil.pid_exists(pid):print('Producer ended before scoring',flush=True);return
        time.sleep(90)
    print('24 hour time limit',flush=True)
if __name__=='__main__':
    if sys.argv[1:]==['watch']:watch()
    elif sys.argv[1:]==['interim']:report(False)
    elif sys.argv[1:]==['final']:report(True)
