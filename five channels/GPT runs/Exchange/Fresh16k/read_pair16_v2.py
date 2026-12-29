"""Read-only preliminary 16k report. Never score partial histories."""
from pair16_v2 import DEST,PROD,PROTOCOL,read,d,check,report
from clearance import span,base
import sys,json,numpy as np
sys.path.insert(0,'C:/cdt_phase_test/anchor_128k_2026-12-17/tools')
import read_71_a4_revised as rule
def fw(v):
    v=np.array(v,float);v-=v.min()
    if v.max()==0:raise ValueError('flat frame')
    q=int(v.argmax());h=v.max()/2;t=0.
    for s in (1,-1):
        m=0
        while m<len(v)-1 and v[(q+s*(m+1))%len(v)]>=h:m+=1
        x,y=v[(q+s*m)%len(v)],v[(q+s*(m+1))%len(v)]
        t+=m+(x-h)/(x-y)
    return float(t)
def estimate(arr):
    v=np.array(arr,float)
    e=max(v.reshape(b,-1).mean(1).std(ddof=1)/np.sqrt(b) for b in [10,20] if len(v)%b==0)
    return [float(v.mean()),float(e)]
def agree(x,y):
    return bool(abs(x[0]-y[0])<=3*np.hypot(x[1],y[1]))
def interpret(w):
    check(len(w)==500 and [x['since'] for x in w]==list(range(100200,200001,200)),'sampling')
    tall=np.array([np.roll(x['nv'],-int(np.argmax(x['nv']))) for x in w]).mean(axis=0)
    active=tall>(tall.max()+tall.min())/2
    peaks=int(np.count_nonzero(active & ~np.roll(active,1)))
    gaps={str(f):float(np.mean([40-span(x['V'],f)>=8 for x in w])) for f in (.01,.05,.10)}
    m=dict(width=[fw(x['nv']) for x in w],layer=[max(x['nv'])/x['N0'] for x in w],point=[max(x['O'])/x['N4'] for x in w])
    # 250 samples per half. For 20 equal batches, pair by interpolation of cumulative sums.
    est={k:estimate(v) for k,v in m.items()}
    halves={k:[half(v[:250]),half(v[250:])] for k,v in m.items()}
    drift=[k for k,(a,b) in halves.items() if not agree(a,b)]
    a,e=est['width']
    try:
        val=rule.local(w,150000)
        score={k:val[k] for k in ('L','U','U2','veto','p','at','last')}
        clean=bool(val['L']<=.135 and not val['veto'])
    except ValueError as error:
        score={'undecided':str(error)};clean=False
    return dict(est=est,halves=halves,drift=drift,peaks=peaks,clear=gaps,stutter=score,clean=clean,
                single=peaks==1 and gaps['0.05']>=.95,inside=8.3<=a<=8.6,compatible=a+2*e>=8.3 and a-2*e<=8.6)
def half(v):
    z=np.array(v,float)
    def se(n):
        x=np.linspace(0,len(z),n+1)
        y=np.interp(x,np.arange(len(z)+1),np.r_[0,np.cumsum(z)])
        return np.std(np.diff(y)/np.diff(x),ddof=1)/np.sqrt(n)
    return [float(z.mean()),float(max(se(10),se(20)))]
def lines(path):
    with path.open() as f:
        for l in f:
            if l.endswith('\n'):yield json.loads(l)
def main():
    design=read(DEST/'design.json')
    check(d.sha(PROTOCOL)==design['files'][PROTOCOL.name],'protocol mismatch')
    gates=list(lines(DEST/'gates.jsonl'))
    if not (DEST/'complete.json').exists():
        print('Pending. No shape reading.',len(gates),'completed blocks')
        if gates:print(json.dumps(gates[-1]))
        return
    done=read(DEST/'complete.json');freeze=read(DEST/'common_frozen.json')
    check(done['gates']==d.sha(DEST/'gates.jsonl') and done['cp']==freeze['cp'] and freeze['last']['ready'],'freeze verification')
    k=done['cp'][2]
    g=[r for r in gates if r['phase']=='measurement']
    check(len(g)==40,'blocks')
    w=[[],[]];buf=[];prev=None
    for i,r in enumerate(lines(DEST/'measurement'/'profiles.jsonl'),1):
        s=i*4;check(r['sweeps']==s and r['k4']==k,'sweep or k4')
        buf.extend(r['counts'])
        if s%5000==0:
            z=report(buf,k,s,prev)
            check(all(g[s//5000-1][a]==b for a,b in z.items()),'monitor verification')
            prev=z;buf=[]
        if s%200==0 and s>100000:
            for j,x in enumerate(r['slots']):
                check(j==x['id'],'changed web');w[j].append(dict(since=s,**x))
    check(s==PROD,'measurement truncated')
    flags=[r['end'] for r in g if not r['here'] or any(not t['ok'] for t in r['between'])]
    results=[interpret(x) for x in w]
    mismatch=[key for key in results[0]['est'] if not agree(*(v['est'][key] for v in results))]
    screen=not any(t>100000 for t in flags) and not mismatch and all(r['clean'] and r['compatible'] and r['single'] and not r['drift'] for r in results)
    print(json.dumps(dict(k4=k,flags=flags,webs=results,mismatch=mismatch,preliminary_only=screen),indent=2,default=lambda x:x.item()))
if __name__=='__main__':main()
