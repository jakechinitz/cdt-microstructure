import json,os,sys,numpy as np,warnings;warnings.simplefilter('ignore')
H=os.path.expanduser('~/mnt/');sys.dont_write_bytecode=True;sys.path.insert(0,H+'anchor_128k_2026-12-17/tools')
import read_71_a4 as a
W={}
for p,hi in(('exchange5_O50k01',1200),('exchange5_O50k01R1',12750),('exchange5_Ofresh200k01',10**9)):
    for l in open(H+p+'/exchange.jsonl'):
        if not l.endswith('\n'):break
        r=json.loads(l)
        if r['epoch']<=hi and r['epoch']%25==0:
            for s in r['slots']:W.setdefault(s['id'],{})[r['epoch']]=s
def amp(w):
    try:return a.amplitude(w)
    except ValueError:return np.nan
for i,n in((0,'fresh8171'),(2,'fresh3299')):
    k=sorted(W[i]);print('\n',n,'measured sweeps',4*(k[-1]-250),list(W[i][k[-1]].keys()));B={}
    for e in k:
        if e>250:B.setdefault((4*(e-250)-1)//10000,[]).append(W[i][e])
    for b in sorted(B):
        w=B[b];P=np.array([x['V'] for x in w],float);nv=np.array([x['nv'] for x in w],float);m=P.mean(0);S=(np.roll(m,1)+m+np.roll(m,-1))/3
        c=2*np.pi*np.arange(80)/80;top=int(S.argmax());pk=[j for j in range(80) if S[j]==S[(j+np.arange(-4,5))%80].max() and S[j]>1.5*m.mean()]
        z=abs((m*np.exp(1j*c)).sum())/m.sum();sh=np.sort(m)[::-1][:20].sum()/m.sum()
        print('  %3d-%3dk U %.3f | humps at layers %s sizes %s | thin layers (<200) %d | in fullest 20 layers %.0f%% | busiest %.1f%% N4 %d'%(10*b,10*b+10,np.nanmean([amp(x) for x in w]),pk,[int(S[j]) for j in pk],(m<200).sum(),100*sh,100*np.mean([max(x['O'])/x['N4'] for x in w]),w[-1]['N4']))
    w=[W[i][e] for e in k if 4*(e-250)>max(100000,0)]
    try:m=a.local([dict(since=j,nv=q['nv'],O=q['O']) for j,q in enumerate(w)],len(w)//2);print('  L since 100k %.3f p %.3f layers %s-%s'%(m['L'],m['p'],m['at'],m['last']),[int(np.exp(np.mean([np.log(q['O'][s%80]) for q in w]))) for s in range(m['at']-1,m['at']+9)])
    except Exception as x:print('  L',x)
    print('  now, pieces per layer (avg last 5k):',' '.join('%d'%x for x in np.mean([W[i][e]['V'] for e in k[-50:]],0)))
