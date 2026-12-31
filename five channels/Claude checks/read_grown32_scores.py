import json,os,sys,numpy as np,warnings;warnings.simplefilter('ignore')
H=os.path.expanduser('~/mnt/');sys.dont_write_bytecode=True;sys.path.insert(0,H+'anchor_128k_2026-12-17/tools')
import read_71_a4_revised as a, read_71_a4 as a0, glob
def fw(v):
    v=np.array(v,float);v-=v.min();q=int(v.argmax());h=v.max()/2;t=0.
    for s in (1,-1):
        m=0
        while m<len(v)-1 and v[(q+s*(m+1))%len(v)]>=h:m+=1
        x,y=v[(q+s*m)%len(v)],v[(q+s*(m+1))%len(v)];t+=m+(x-h)/(x-y)
    return t
for ph in('settle','measurement'):
    p=H+'ordinary5_Grown32k01/%s/profiles.jsonl'%ph
    if not os.path.exists(p):print('no',ph);continue
    R=[]
    for l in open(p):
        if not l.endswith('\n'):break
        r=json.loads(l)
        if r['sweeps']%100==0:R.append((r['sweeps'],r['slots']))
    for j in(0,1):
        for b in range(0,R[-1][0],5000):
            w=[(s,x[j]) for s,x in R if b<s<=b+5000]
            if len(w)<8:continue
            U=[]
            for _,x in w:
                try:U.append(a0.amplitude(x))
                except Exception:pass
            try:L='%.3f'%a.local([dict(since=s,**x) for s,x in w],b+2500)['L']
            except Exception as e:L=str(e)[:30]
            print(ph,'web',j+1,'%d-%dk'%(b/1000,b/1000+5),'width %.1f eff %.1f busiest %.1f%% U %.3f L %s'%(np.mean([fw(x['nv']) for _,x in w]),np.mean([sum(x['V'])**2/np.square(x['V']).sum() for _,x in w]),100*np.mean([max(x['O'])/x['N4'] for _,x in w]),np.mean(U),L))
