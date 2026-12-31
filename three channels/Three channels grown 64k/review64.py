"""Post-completion integrity check, paired block analysis and inherited final grades."""
from queue64 import *
from itertools import groupby
def compare(parent,w):
    check(len(w)==1000 and [r['since'] for r in w]==list(range(200,200001,200)),'cadence')
    blocks=[a.block(w,t,t+20000) for t in range(0,200000,20000)]
    halves=[a.block(w,t,t+100000) for t in [0,100000]]
    try:
        shape=grade.S.interpret(w[500:])
        for q in ('single','inside','compatible'):shape.pop(q,None)
        check(shape['stutter'].get('L')==halves[1].get('L'),'second half')
    except (ArithmeticError,ValueError) as e:shape=dict(issue=str(e))
    z=baseline.summarize(blocks)
    ref=parent['summary']
    def usable(y):return y['median_L'] is not None and y['high_bounds'][0]==y['high_bounds'][1]
    valid=bool(usable(z) and usable(ref) and parent['coverage']>=.95 and parent['peaks']==1 and shape.get('peaks')==1 and shape['clear']['0.05']>=.95)
    warnings=None
    if valid:
        warnings=dict(frequency=z['high_bounds'][0]>=ref['high_bounds'][0]+2,
                      strength=z['median_L']-ref['median_L']>=.030,
                      duration=z['longest_bounds'][0]>=ref['longest_bounds'][0]+2)
    labels=[x['level'] for x in blocks]
    z['returns_to_low']=[j+2 for j in range(1,9) if labels[j:j+2]==['low','low'] and labels[j-1]!='low'
                         and 'high' in labels[:j] and ''.join(labels[:j]).rfind('high')>''.join(labels[:j]).rfind('lowlow')]
    z['sustained_high_count']=sum(int(x['blocks']>=2) for x in z['high_episodes'])
    for x in z['high_episodes']:
        parity=[]
        for y in blocks[x['start']-1:x['end']]:
            r=[np.log(np.asarray(v['O'],float)) for v in w[(y['first']-200)//200:y['end']//200]]
            ix=(int(y['at'])+np.arange(8))%40
            parity.append(dict(at=y['at'],last=y['last'],even_minus_odd_log=float(2*np.mean(np.asarray(r)[:,ix]*(-1.)**ix))))
        x['location_check']=parity
    return dict(summary=z,blocks=blocks,halves=halves,shape=shape,warnings=warnings,parent=ref)
def decision(rows):
    w=[v['warnings'] for v in rows.values()]
    if any(v is None for v in w):return 'unresolved'
    shared=[k for k in w[0] if all(v[k] for v in w)]
    if shared:return 'replicated warning for '+', '.join(shared)
    if any(any(v.values()) for v in w):return 'mixed'
    return 'no large increase detected'
def score_check():
    priorrows=read(DRAFT/'BASELINE_32K.json')
    w=[[],[]]
    with (o.data/'profiles.jsonl').open('rb') as f:
        for j,line in enumerate(f,1):
            if j%50==0:
                q=json.loads(line)
                for i,r in enumerate(q['slots']):w[i].append(dict(since=q['sweeps'],**r))
    rows={}
    for i,k in enumerate(('web1','web2')):
        u=compare(priorrows[k],w[i])
        check(u['blocks']==priorrows[k]['blocks'] and not any(u['warnings'].values()),'self comparison')
        rows[k]=u
    check(decision(rows)=='no large increase detected','paired comparison')
    for v in rows.values():v['warnings']['strength']=True
    check(decision(rows)=='replicated warning for strength','shared')
    rows['web1']['warnings']['strength']=False
    check(decision(rows)=='mixed','mixed')
    rows['web1']['warnings']=None
    check(decision(rows)=='unresolved','unresolved')
    log('Parent readout and decision checks passed')
def gather():
    plan=verify()
    check(plan==read(RUN/'design.json') and read(RUN/'launch.json')['lock']==sha(LOCK),'manifest')
    check(len(read(RUN/'actual_replay.json'))==2 and all(x['exact'] for x in read(RUN/'actual_replay.json')),'replay')
    full=read(RUN/'complete.json')
    check(full['end']==200000 and full['discard']==632000 and full['volume']==sha(RUN/'volume.jsonl'),'volume digest')
    history=list(map(json.loads,(RUN/'volume.jsonl').read_text().splitlines()))
    check(len(history)==832,'volume blocks')
    prev=read(PARENT/'verified.json')
    refs=[];geometry=[[],[]]
    for i,item in enumerate(prev['items']):
        ref,u=a.spatial(PARENT/item['file'],item['state'],0,i)
        refs.append(ref);geometry[i].append(u)
    windows={k:[[],[]] for k in ['age','main']}
    k=K;applied=[];h=iter(history)
    for label,limit in PHASES:
        home=RUN/label;summary=read(home/'complete.json')
        opening=read(home/'block_00000000'/'verified.json')
        check(opening['signature']==plan['config']['engine'] and all(opening[z]==prev[z] for z in ('items','streams','random')),'handoff')
        for q in opening['items']:check(sha(home/'block_00000000'/q['file'])==q['sha256'],'opening state')
        check(sha(home/'profiles.jsonl')==summary['profiles'] and summary['end']==limit,'profiles')
        buf=[]
        with (home/'profiles.jsonl').open('rb') as f:
            for j,line in enumerate(f,1):
                row=json.loads(line);t=j*4
                check(t==row['sweeps'] and row['k4']==k,'settings')
                n=[schedule(label,l) for l in range(t-3,t+1)]
                counts=np.asarray(row['counts']);stats=np.asarray(row['stats'])
                check(counts.shape==(4,2,2) and np.all(abs(counts[:,:,0]-np.array(n)[:,None])<.04*np.array(n)[:,None]),'volume tolerance')
                check(stats.shape==(2,7,3) and np.all(stats.sum((1,2))==sum(G.attempts(l) for l in n)),'attempts')
                buf.extend(row['counts'])
                tag='main' if label=='measurement' else ('age' if label=='settle' and 300000<t<=500000 else None)
                for i,m in enumerate(row['slots']):
                    check(m['id']==i and sum(m['V'])==m['N41'] and sum(m['nv'])==m['N0'] and counts[-1,i].tolist()==[m['N41'],m['N32']],'counts')
                    if tag and not t%200:windows[tag][i].append(dict(since=t-(300000 if tag=='age' else 0),**m))
                if t%1000:continue
                logrow=next(h)
                shift=np.mean(np.asarray(buf)[:,:,0],axis=0)-np.mean([schedule(label,l) for l in range(t-999,t+1)]);buf=[]
                check(logrow['end']==t and logrow['phase']==label and logrow['offsets']==shift.tolist() and logrow['used']==k,'record')
                k=update(label,t,shift,k,applied)
                check(k==logrow['next_k4'],'tuning')
                folder=home/f'block_{t:08d}';prev=read(folder/'verified.json')
                check(prev['epoch']==t and prev['signature']==plan['config']['engine'] and row['slots']==[x['state'] for x in prev['items']] and len(set(prev['streams']))==2,'checkpoint')
                for i,z in enumerate(prev['items']):
                    path=folder/z['file'];check(sha(path)==z['sha256'],'checkpoint geometry')
                    if tag and not t%10000:
                        _,u=a.spatial(path,z['state'],t+(600000 if tag=='main' else 0),i,refs[i])
                        geometry[i].append(dict(window=tag,**u))
        check(t==limit and sha(folder/'verified.json')==summary['endhash'] and summary['cp']==list(cp(k)),'end of phase')
    check(len(applied)==20 and read(RUN/'frozen.json')==dict(cp=list(cp(k)),applied=applied,after=60000) and full['cp']==list(cp(k)),'freeze')
    return windows,geometry,history
def score():
    windows,geometry,hist=gather()
    parents=read(DRAFT/'BASELINE_32K.json')
    original=read(PRIOR)['branches']
    out=RUN/('score_'+dt.datetime.now().strftime('%Y%m%d_%H%M%S_%f'));out.mkdir()
    summaries={}
    for tag,w in windows.items():
        rows={}
        for i,name in enumerate(('web1','web2')):
            u=compare(parents[name],w[i]);s=u['shape']
            before=original[name]['shape']['est']['width'][0]
            width=s.get('est',{}).get('width',[None])[0]
            u['width_check']=dict(parent=before,expected=before*2**.25,factor=width/before if width is not None else None)
            if tag=='main':
                g=grade.criteria(grade.A.score(out/name,w[i][500:]))
                u.update(gravity=g,geometry=geometry[i],passes=bool(s.get('peaks')==1 and s.get('clean') and not g['excluded'] and .80<=g.get('R',0)<=1.25))
            rows[name]=u
        summaries[tag]=dict(branches=rows,decision=decision(rows))
    main=summaries['main'];m=main['branches']
    flags=[]
    for key in ('width','point','layer'):
        try:
            if not grade.S.agree(*(v['shape']['est'][key] for v in m.values())):flags.append(key)
        except KeyError:flags.append('unavailable '+key)
    results=dict(plan=sha(LOCK),comparisons=summaries,agreement_flags=flags,both_meet_marks=all(x['passes'] for x in m.values()),
        age_disagreement=main['decision']!=summaries['age']['decision'],extension=False,
        offsets=np.mean([x['offsets'] for x in hist if x['phase']=='measurement' and x['end']>100000],axis=0).tolist())
    grade.A.save(out/'results.json',results)
    lines=['# Two grown 64k paths','', 'Main window, '+main['decision']+'. Matched age, '+summaries['age']['decision']+'.','']
    for tag in ('main','age'):
        for name,v in summaries[tag]['branches'].items():
            z=v['summary'];g=v.get('gravity',{})
            lines.append(f"* {tag}, {name}, high blocks {z['high_bounds']}, median L {z['median_L']}, longest in blocks {z['longest_bounds']}, last L {v['halves'][1].get('L')}, R {g.get('R')}, exclusions {g.get('excluded')}.")
    lines+=['','Only the main window has gravity scores. Excluded fits receive no verdict. Each child shares ancestry with its own 32k reference. Blocks have memory. See results.json for full diagnostics.']
    with (out/'REPORT.md').open('x',encoding='utf8') as f:f.write('\n'.join(lines)+'\n')
    log('Saved',out,main['decision'])
if __name__=='__main__':
    if sys.argv[1:]==['check']:score_check()
    elif sys.argv[1:]==['score']:score()
