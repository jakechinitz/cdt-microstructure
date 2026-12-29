import json,os,sys,numpy as np,warnings;warnings.simplefilter('ignore')
H=os.path.expanduser('~/mnt/');sys.dont_write_bytecode=True;sys.path.insert(0,H+'anchor_128k_2026-12-17/tools')
import read_71_a4_revised as a
import read_71_a4 as a0
R=[]
for l in open('/sessions/rcw-01nzhxjzpmwhrnh4jcecab6w/mnt/ordinary5_Fresh16kFrozen01/measurement/profiles.jsonl'):
    if not l.endswith('\n'):break
    r=json.loads(l)
    if r['sweeps']%200==0:R.append((r['sweeps'],r['k4'],r['slots']))
print(len(R),R[-1][0],list(R[-1][2][0]))
def fw(v):
    v=np.array(v,float);v-=v.min();q=int(v.argmax());h=v.max()/2;t=0.
    for s in (1,-1):
        m=0
        while m<len(v)-1 and v[(q+s*(m+1))%len(v)]>=h:m+=1
        x,y=v[(q+s*m)%len(v)],v[(q+s*(m+1))%len(v)];t+=m+(x-h)/(x-y)
    return t
for j in(0,1):
    print('web',j+1)
    for b in range(0,(R[-1][0]+199)//10000*10000+1,10000):
        w=[(s,x[j]) for s,k,x in R if b<s<=b+10000];
        if len(w)<5:continue
        V=np.array([x['V'] for _,x in w],float);m=V.mean(0)
        S=(np.roll(m,1)+m+np.roll(m,-1))/3
        pk=[i for i in range(40) if S[i]==S[(i+np.arange(-3,4))%40].max() and S[i]>1.3*m.mean()]
        eff=np.mean([(v.sum()**2/(v**2).sum()) for v in V])
        try:
            z=a.local([dict(since=s,**x) for s,x in w],b+5000);L='%.3f'%z['L']
        except Exception as e:L='('+str(e)[:40]+')'
        def am(x):
            try:return a0.amplitude(x)
            except Exception:return np.nan
        print(' %2d-%2dk width %.1f eff layers %.1f humps %s sizes %s thin %d full10 %.0f%% busiest %.1f%% U %.3f L %s'%(b/1000,b/1000+10,np.mean([fw(x['nv']) for _,x in w]),eff,pk,[int(S[i]) for i in pk],(m<100).sum(),100*np.sort(m)[::-1][:10].sum()/m.sum(),100*np.mean([max(x['O'])/x['N4'] for _,x in w]),np.nanmean([am(x) for _,x in w]),L))
    print('  last 5k layers',' '.join('%d'%i for i in np.mean([x[j]['V'] for s,k,x in R if s>R[-1][0]-5000],0)))
    print('  biggest point ',' '.join('%d'%i for i in np.mean([x[j]['O'] for s,k,x in R if s>R[-1][0]-5000],0)))
for j in (0,1):
    for lo in (0,20000):
        w=[dict(since=s,**x[j]) for s,k,x in R if s>lo]
        try:z=a.local(w,(lo+R[-1][0])/2);print('web',j+1,'since',lo,'L %.3f veto %s p %.3f layers %s-%s'%(z['L'],z['veto'],z['p'],z['at'],z['last']))
        except Exception as e:print('web',j+1,'since',lo,e)
