"""Read-only supplementary OP2 analysis after the registered report. No sampler imports."""
import sys, json, csv, hashlib, io, statistics as st
from pathlib import Path
import psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
D=Path(__file__).resolve().parent
L=D.parent/'Three channels grown 64k'
P=Path('C:/cdt_phase_test/ordinary3_Grown32k01')
C=P.parent/'ordinary3_FastGrown64k01'
B=D.parent/'Three channels 64k draft/BASELINE_32K.json'
def read(p):return json.loads(p.read_bytes())
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(name,s):
    p=D/name;raw=s.encode('utf-8')
    if p.exists():
        assert p.read_bytes()==raw,('prior output differs',name)
    else:
        with p.open('xb') as out:out.write(raw)
def table(name,rows):
    f=io.StringIO(newline='')
    w=csv.DictWriter(f,fieldnames=list(rows[0]))
    w.writeheader();w.writerows(rows);save(name,f.getvalue())
def op(m):
    j=m.index(max(m))
    return m[j]-(m[j-1]+m[(j+1)%len(m)])/2
def selection(home,offset,limit,n):
    done=read(home/'complete.json')
    assert done['end']==limit
    sha=hashlib.sha256(); rows=[[],[]]
    with (home/'profiles.jsonl').open('rb') as f:
        for j,line in enumerate(f,1):
            sha.update(line)
            if j%50 or not offset<j*4<=offset+200000:continue
            r=json.loads(line)
            assert r['sweeps']==j*4 and len(r['slots'])==2
            for i,x in enumerate(r['slots']):
                v=x['N41'];m=x['O']
                assert i==x['id'] and v==sum(x['V']) and abs(v/n-1)<.04 and len(m)==40 and min(m)>0
                a=op(m)
                rows[i].append((a,100*a/v))
    assert j*4==limit and sha.hexdigest()==done['profiles'] and all(len(r)==1000 for r in rows)
    return rows
def summary(tag,rows,grades):
    out=[]
    for i,k in enumerate(('web1','web2')):
        g=grades[k]
        for label,length in (('block',100),('half',500),('whole',1000)):
            for j in range(1000//length):
                a,b=j*length,(j+1)*length
                raw,q=zip(*rows[i][a:b])
                u={}
                if label=='block':u=g['blocks'][j]
                if label=='half':
                    if 'halves' in g:u=g['halves'][j]
                    elif j==1:u={'L':g['final_L']}
                if 'end' in u:assert u['end']==b*200
                out.append(dict(sample=tag,web=k,period=label,start_exclusive=200*a,end=b*200,n=length,
                    mean_OP2=st.mean(raw),pct=st.mean(q),median_pct=st.median(q),L=u.get('L'),level=u.get('level')))
    return out
def parents():
    base=read(B)
    assert [base[k]['origin'] for k in ('web1','web2')]==[312558,332639]
    p=summary('parent',selection(P/'measurement',0,200000,32000),base)
    with (D/'windows.csv').open() as f:
        past={r['path']:r for r in csv.DictReader(f) if r['tag']=='main'}
    for r in p:
        if r['period']=='half' and r['end']==200000:
            ref=past['Parent'+r['web'][-1]]
            assert abs(float(ref['pct'])-r['pct'])<1e-10 and float(ref['L'])==r['L']
    return p
def render(rows):
    lines=['# CDT bifurcation reading alongside the locked 64k results','',
      'Descriptive only. Compare the same two original lineages. Percentages are mean 100 × OP₂/N₄₁ with actual volume at each observation. Age covers settling sweeps 300,001 to 500,000. Main covers all 200,000 measurement sweeps. The last half is the final grading interval.','',
      '| Lineage | Sample | Mean OP₂ | Full % | First half % | Last half % | Last L |',
      '|---|---|---:|---:|---:|---:|---:|']
    for web in ('web1','web2'):
        for tag in ('parent','age','main'):
            a,b,c=[r for r in rows if r['web']==web and r['sample']==tag and r['period']!='block']
            l='unresolved' if b['L'] is None else f"{b['L']:.3f}"
            lines.append(f"| {web} | {tag} | {c['mean_OP2']:.2f} | {c['pct']:.3f} | {a['pct']:.3f} | {b['pct']:.3f} | {l} |")
    lines+=['','[All ten blocks per window and both halves](OP64.csv) · [Method](OP64_PLAN.md)',
      '','OP₂ and L reuse the same vertex counts. The 40-layer period is fixed. Changes in volume per layer can alter normalized OP₂. No new thresholds, phase assignments or eligibility decisions.']
    return '\n'.join(lines)+'\n'
def run(mode):
    assert __debug__ and mode in ('check','finish')
    assert op([6,2,2,4])==3 and op([5]*40)==0 and op([2,7]*20)==5
    assert digest(L/'MARKS.sha256')=='66121386462d26580892d4884017d399e9cf7c190a3c121c0762a02b0e9ad08b'
    h=digest(L/'PLAN.json')
    assert h=='9d3463ac6be2a506cff5f31fd8c8717eb278e04186fdaa305dbcb621f0488b42' and h==read(C/'launch.json')['lock']
    assert read(C/'design.json')==read(L/'PLAN.json')
    if mode=='finish':
        available=[f for f in C.glob('score_*/results.json') if (f.parent/'REPORT.md').exists() and read(f)['plan']==h]
        if not available:print('Pending locked report');return
        assert len(available)==1 and read(C/'complete.json')['end']==200000
        comp=read(available[0])['comparisons']
    rows=parents()
    if mode=='check':
        demo=rows+[dict(r,sample=k) for k in ('age','main') for r in rows]
        assert len(rows)==26 and len(render(demo).splitlines())>=14
        for r in rows:
            if r['period']!='block':print(r['web'],r['period'],r['end'],r['pct'],r['L'])
        print('Validated 32k parents, saved readings and test rendering. No live geometry read.');return
    for k,z,s,n in [('age','settle',300000,600000),('main','measurement',0,200000)]:
        rows.extend(summary(k,selection(C/z,s,n,64000),comp[k]['branches']))
    assert len(rows)==78
    report=render(rows)
    table('OP64.csv',rows); save('OP64.md',report)
    print(report)
if __name__=='__main__':run(*sys.argv[1:])
