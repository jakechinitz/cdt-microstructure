import json,os,sys,numpy as np,warnings;warnings.simplefilter('ignore')
H=os.path.expanduser('~/mnt/');sys.dont_write_bytecode=True;sys.path.insert(0,H+'anchor_128k_2026-12-17/tools')
import read_71_a4 as a
try:import read_71_a4_revised as rv
except Exception as x:rv=None;print('no revised',x)
W=[[],[]]
for l in open(H+'ordinary5_Fresh16k01/discard/profiles.jsonl'):
    s=int(l[l.find('"sweeps":')+9:l.find(',')])
    if s%200:continue
    r=json.loads(l)
    for j,x in enumerate(r['slots']):W[j].append(dict(since=s,**x))
def fw(v):
    v=np.array(v,float);v-=v.min();q=int(v.argmax());h=v.max()/2;t=0.;L=len(v)
    for s in(1,-1):
        m=0
        while m<L-1 and v[(q+s*(m+1))%L]>=h:m+=1
        x,y=v[(q+s*m)%L],v[(q+s*(m+1))%L];t+=m+(x-h)/(x-y)
    return t
def amp(w):
    try:return a.amplitude(w)
    except Exception:return np.nan
print(list(W[0][0]))
for j,n in((0,'fresh16171'),(1,'fresh16399')):
    print(n)
    for b in range(8):
        w=[x for x in W[j] if b*10000<x['since']<=b*10000+10000]
        V=np.array([x['V'] for x in w],float);m=V.mean(0);S=(np.roll(m,1)+m+np.roll(m,-1))/3
        pk=[i for i in range(40) if S[i]==S[(i+np.arange(-3,4))%40].max() and S[i]>1.3*m.mean()]
        P=V/V.sum(1)[:,None]
        print('  %d-%dk width %.1f eff layers %.1f U %.3f biggest layer %.1f%% busiest %.1f%% thin(<60) %d peaks %s'%(10*b,10*b+10,np.mean([fw(x['nv']) for x in w]),(1/(P**2).sum(1)).mean(),np.nanmean([amp(x) for x in w]),100*np.mean([max(x['nv'])/sum(x['nv']) for x in w]),100*np.mean([max(x['O'])/x['N4'] for x in w]),(m<60).sum(),[(i,int(S[i])) for i in pk]))
    for lo,hi in((20000,50000),(50000,80000),(40000,80000)):
        w=[x for x in W[j] if lo<x['since']<=hi]
        for nm,M in(('old',a),('rev',rv)):
            if M is None:continue
            try:z=M.local(w,(lo+hi)//2);print('   L',nm,lo,hi,{k:(round(float(z[k]),3) if isinstance(z[k],(float,np.floating)) else z[k]) for k in('L','veto','p','at','last') if k in z})
            except Exception as x:print('   L',nm,lo,hi,x)
    print('  last 5k V:',' '.join('%d'%x for x in np.mean([x['V'] for x in W[j][-25:]],0)))
    print('  last 5k O:',' '.join('%d'%x for x in np.mean([x['O'] for x in W[j][-25:]],0)))
