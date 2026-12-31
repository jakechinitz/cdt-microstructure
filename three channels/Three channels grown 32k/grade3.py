"""Integrity checks, inherited scoring and two-size diagnostic."""
from grow3 import *
from score import criteria,A,S,V
def main():
    if not (run/'complete.json').exists():
        print('Pending. No profiles read.');return
    conf=verify()
    check(read(run/'design.json')==conf and read(run/'launch.json')['lock']==sha(LOCK),'design')
    freeze=read(run/'frozen.json');last=read(run/'complete.json')
    check(last['cp']==freeze['cp']==list(cp(math.fsum(freeze['applied'])/20)) and last['end']==200000 and last['discard']==316000,'frozen settings')
    check(sha(run/'volume.jsonl')==last['volume'],'volume file')
    hist=[json.loads(l) for l in (run/'volume.jsonl').read_text().splitlines()]
    check(len(hist)==516,'block count')
    windows=[[],[]];prev=read(src/'verified.json');k=conf['cp_parent'][2];applied=[]
    for phase,limit in phases:
        home=run/phase
        opening=read(home/'block_00000000/verified.json')
        if prev:check(all(prev[t]==opening[t] for t in ['items','streams','random','signature']),'handoff')
        meta=read(home/'complete.json')
        f=home/'profiles.jsonl'
        check(sha(f)==meta['profiles'] and meta['end']==limit and meta['cp']==(list(cp(k)) if phase=='ramp' else freeze['cp']),'profiles')
        buf=[]
        with f.open() as stream:
            for m,line in enumerate(stream,1):
                t=4*m
                q=json.loads(line)
                check(q['sweeps']==t and q['k4']==k,'sweep')
                counts=np.asarray(q['counts'])
                targets=np.array([target(phase,n) for n in range(t-3,t+1)])[:,None]
                check(counts.shape==(4,2,2) and np.all(abs(counts[:,:,0]-targets)<.04*targets),'pin')
                stats=np.asarray(q['stats'])
                check(stats.shape==(2,7,3) and (stats.sum((1,2))==sum(attempts(int(u)) for u in targets[:,0])).all(),'proposal counts')
                buf.extend(q['counts'])
                for i,x in enumerate(q['slots']):
                    check(i==x['id'] and sum(x['V'])==x['N41'] and sum(x['nv'])==x['N0'] and counts[-1,i].tolist()==[x['N41'],x['N32']],'web')
                    if phase=='measurement' and t>100000 and t%200==0:windows[i].append(dict(since=t,**x))
                if t%1000==0:
                    off=np.mean(np.asarray(buf)[:,:,0],axis=0)-np.mean([target(phase,n) for n in range(t-999,t+1)]);buf=[]
                    r=hist.pop(0)
                    check(r['phase']==phase and r['end']==t and r['used']==k and r['offsets']==off.tolist(),'monitor')
                    if phase=='settle' and t<=60000:
                        if t>40000:applied.append(k)
                        k=float(k+np.clip(.0005*off.mean(),-.003,.003)) if t<60000 else math.fsum(applied)/20
                    check(k==r['next_k4'],'update')
                    b=home/('block_%08d'%t)
                    prev=read(b/'verified.json')
                    check(prev['epoch']==t and prev['signature']==conf['signature'] and q['slots']==[z['state'] for z in prev['items']],'checkpoint')
                    for item in prev['items']:check(sha(b/item['file'])==item['sha256'],'checkpoint file')
        check(t==limit and sha(b/'verified.json')==meta['endhash'],'terminal')
    check(not hist and applied==freeze['applied'],'freeze schedule')
    out=run/('score_'+dt.datetime.now().strftime('%Y%m%d_%H%M%S_%f'));out.mkdir()
    grades={};rows={}
    for i,w in enumerate(windows):
        name='web'+str(i+1)
        row=criteria(A.score(out/name,w));rows[name]=row
        try:
            s=S.interpret(w)
            for key in ('single','inside','compatible'):s.pop(key,None)
        except (ValueError,ArithmeticError) as exc:s={'issue':str(exc)}
        grades[name]=dict(shape=s,gravity=row,
            passes=bool(s.get('peaks')==1 and s.get('clean') and not row['excluded'] and .8<=row.get('R',0)<=1.25))
    mismatch=[]
    for key in ('width','point','layer'):
        try:
            if not S.agree(*(u['shape']['est'][key] for u in grades.values())):mismatch.append(key)
        except KeyError:mismatch.append('unavailable '+key)
    v=[x for x in map(json.loads,(run/'volume.jsonl').read_text().splitlines()) if x['phase']=='measurement' and x['end']>100000]
    prior=read(result16)['branches']
    for name,u in grades.items():
        before=prior[name]['shape']['est']['width'][0]
        u['size_check']=dict(parent=before,expected=before*2**.25,
            factor=u['shape']['est']['width'][0]/before if 'est' in u['shape'] else None)
        u['high_alternation']=u['shape'].get('stutter',{}).get('L',-1)>=.165
    summary=dict(locked=sha(LOCK),cp=last['cp'],scored_mean_offsets=np.mean([x['offsets'] for x in v],axis=0),
                 branches=grades,agreement_flags=mismatch,gravity_pool=A.pool(rows),
                 both_meet_marks=all(u['passes'] for u in grades.values()),extension=False)
    A.save(out/'results.json',summary)
    print('Final report',out,flush=True)
if __name__=='__main__':main()
