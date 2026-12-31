"""Frozen diagnostics, no sampler invocation."""
import opposite as o
from opposite import grade,here,out,read,sha,check,np,K,names,Path,sys,json
sys.path.insert(0,str(here.parent/'H coarse gravity'))
import hump_metrics as hm
def classify(z):
    if 'L' not in z:return 'unresolved'
    if z['L']<=.135 and not z['veto']:return 'low'
    if z['L']>=.165 and z['p']<=.10:return 'high'
    return 'between'
def block(w,lo,hi):
    rows=[r for r in w if lo<r['since']<=hi]
    check([r['since'] for r in rows]==list(range(lo+200,hi+1,200)),'block continuity')
    try:
        m=grade.S.rule.local(rows,(lo+hi)//2)
        z={k:m[k] for k in ['L','p','U','U2','veto','at','last']}
    except ValueError as err:z={'reason':str(err)}
    return dict(first=lo+200,end=hi,level=classify(z),width=float(np.mean([grade.S.fw(x['nv']) for x in rows])),**z)
def visits(b):
    episodes=[]
    for j in range(1,len(b)):
        x=b[j]['level']
        if x in ('low','high') and b[j-1]['level']==x and (j<2 or b[j-2]['level']!=x):
            episodes.append(dict(level=x,from_sweep=b[j-1]['first'],confirmed_at=b[j]['end']))
    return episodes
def spatial(f,state,t,i,ref=None):
    with np.load(f,allow_pickle=False) as q:
        a=q['v'];v=q['p'][:,1:6].astype(np.int32)
    top,g=hm.peak_data(a,v,state)
    n=np.asarray(state['V'])//2
    if ref is None:
        val,mask=hm.stats(n,g[:,0]);ref=(top,mask,1 if val>=0 else -1)
    b,mask,s=ref
    u=hm.row(a,v,state,top,g,s,b,b,t+20000000*(i//2 if t==0 else i+3)+319)
    u['start_leaders']=dict(total=len(mask),**{k:sum(r[j] for j in mask) for k,r in u['baseline'].items()})
    return ref,dict(sweep=t,**u)
def preflight():
    # Match the preexisting 80k screen, then test both readers on the selected states.
    r=[[],[]]
    with open(o.data/'profiles.jsonl','rb') as f:
        for k,line in enumerate(f,1):
            t=k*4
            if t>180000:break
            if t%200 or t<=100000:continue
            z=json.loads(line);check(z['sweeps']==t,'input step')
            for i,x in enumerate(z['slots']):r[i].append(dict(since=t,**x))
    for j in range(2):
        b=block(r[j],100000,180000)
        check(b['level']==('low','high')[j] and abs(b['L']-(.100,.182)[j])<.001,'source classification')
        f=o.seedpath/f'{j}.npz'
        _,u=spatial(f,r[j][-1],0,2*j)
        o.log('Source',j,b['level'],b['L'],'distance',u['distance_log100'])
    check([x['level'] for x in visits([dict(level=v,first=i,end=i) for i,v in enumerate(('high','high','high','low','low','between','low','high','high'))])]==['high','low','high'],'episode check')
def collect():
    c=o.verify()
    check(c==read(out/'design.json') and read(out/'launch.json')['lock']==sha(o.LOCK),'launch')
    done=read(out/'complete.json');folder=out/'paths'
    check(done['end']==200000 and done['profiles']==sha(folder/'profiles.jsonl') and done['last']==sha(folder/'block_00200000'/'verified.json'),'completion')
    w=[[] for _ in names];frames=[[] for _ in names];refs=[None]*4
    def inspect(t,row=None):
        folder0=folder/('block_%08d'%t);v=read(folder0/'verified.json')
        check(v['epoch']==t and v['signature']==c['config']['signature'] and len(v['items'])==4,'checkpoint')
        if t:check(len(set(v['streams']))==4 and row['slots']==[x['state'] for x in v['items']],'terminal streams')
        for i,b in enumerate(v['items']):
            p=folder0/b['file']
            check(sha(p)==b['sha256'] and b['state']['id']==i,'branch integrity')
            if not t:check(b['sha256']==sha(o.seedpath/f'{i//2}.npz'),'ancestor')
            if t%10000==0:
                refs[i],u=spatial(p,b['state'],t,i,refs[i])
                frames[i].append(u)
    inspect(0)
    with open(folder/'profiles.jsonl') as f:
        for seq,line in enumerate(f,1):
            t=4*seq;row=json.loads(line)
            check(row['sweeps']==t and row['k4']==K and len(row['slots'])==4,'step')
            cnt=np.asarray(row['counts']);st=np.asarray(row['stats'])
            check(cnt.shape==(4,4,2) and np.all(np.abs(cnt[:,:,0]-32000)<1280),'counts')
            check(st.shape==(4,7,3) and np.all(st.sum((1,2))==4*56320),'moves')
            for i,x in enumerate(row['slots']):
                check(x['id']==i and cnt[-1,i].tolist()==[x['N41'],x['N32']] and sum(x['V'])==x['N41'] and sum(x['nv'])==x['N0'],'saved state')
                if t%200==0:w[i].append(dict(since=t,**x))
            if t%1000==0:inspect(t,row)
        check(t==done['end'],'end')
    return w,frames
def fmt(a):
    return '—' if a is None else f'{a:.3f}'
def report(results):
    lines=['# Opposite 32k starts','', 'Four independent random streams from two selected histories. Adjacent windows share memory. Short-window fractions describe these paths and cannot establish equilibrium odds.','',
        '| Path | Low / high / between / unresolved out of 10 | First 100k L | Last 100k L | Last class | Mean width | Gravity R | Exclusions |',
        '|---|---|---:|---:|---|---:|---:|---|']
    for k,q in results.items():
        g=q['gravity']
        lines.append('| '+' | '.join([k,' / '.join(map(str,q['counts'])),fmt(q['halves'][0].get('L')),fmt(q['halves'][1].get('L')),q['halves'][1]['level'],fmt(q['halves'][1]['width']),fmt(g.get('R')),', '.join(g['excluded']) or 'none'])+' |')
    lines+=['','R receives no verdict wherever exclusions are listed. A high alternation flag and an eligible gravity result can coexist.','', '## Visits in 20k intervals','']
    for k,q in results.items():
        e=', '.join('%s by %dk'%(x['level'],x['confirmed_at']//1000) for x in q['visits']) or 'none'
        lines+=['* '+k+'   '+ ' → '.join(x['level'] for x in q['blocks'])+'. Sustained visits include '+e+'.']
    for a,keys in [('Lower',names[:2]),('Higher',names[2:])]:
        count=np.sum([results[k]['counts'] for k in keys],axis=0)
        lines+=['',f'{a} start had {count[1]}/20 high, {count[0]}/20 low, {count[2]} between and {count[3]} unresolved blocks.']
    lines+=['','## Gravity by final-window class','']
    for key in ('high','low','between','unresolved'):
        elig=[k+' '+fmt(q['gravity'].get('R')) for k,q in results.items() if q['halves'][1]['level']==key and not q['gravity']['excluded']]
        lines+=['* '+key+'   '+(', '.join(elig) or 'no eligible estimates')]
    lines+=['','See results.json for peak and distance contrasts, survival, half-window checks and fit uncertainties. No branch was dropped.']
    with open(out/'REPORT.md','x',encoding='utf8') as f:f.write('\n'.join(lines)+'\n')
def score():
    w,frames=collect()
    results={}
    for i,k in enumerate(names):
        rows=w[i];b=[block(rows,t,t+20000) for t in range(0,200000,20000)]
        halves=[block(rows,t,t+100000) for t in (0,100000)]
        z=rows[500:]
        try:
            s=grade.S.interpret(z)
            for key in ('single','inside','compatible'):s.pop(key,None)
            check(s['stutter'].get('L')==halves[1].get('L'),'rule cross-check')
        except (ValueError,ArithmeticError) as exc:s={'issue':str(exc)}
        g=grade.criteria(grade.A.score(out/k,z))
        cnt=[sum(m['level']==x for m in b) for x in ('low','high','between','unresolved')]
        results[k]=dict(counts=cnt,blocks=b,halves=halves,visits=visits(b),shape=s,gravity=g,
            offsets=[float(np.mean([v['N41']-32000 for v in rows[a:a+500]])) for a in (0,500)],
            joint=bool(s.get('peaks')==1 and s.get('clean') and not g['excluded'] and .8<=g.get('R',0)<=1.25),geometry=frames[i])
        o.log(k,cnt,halves[1]['level'],g.get('R'),g['excluded'])
    grade.A.save(out/'results.json',results)
    report(results)
if __name__=='__main__':score()
