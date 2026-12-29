import json,os,sys,numpy as np
H=os.path.expanduser('~/mnt/');E=os.path.expanduser('~/mnt/Sol and Fable/02 Research/Boundary growth 2026-12-25/R5 200k/Exchange')
sys.dont_write_bytecode=True;sys.path.insert(0,H+'anchor_128k_2026-12-17/tools')
import read_71_a4 as a
def rd(*ps):
    d={}
    for p,hi in ps:
        for l in open(H+p+'/exchange.jsonl'):
            if not l.endswith('\n'):break
            r=json.loads(l)
            if r['epoch']<=hi:d[r['epoch']]=r['slots']
    return d
def fw(v):
    v=v-v.min();q=int(v.argmax());h=v.max()/2;t=0.
    for s in(1,-1):
        m=0
        while m<79 and v[(q+s*(m+1))%80]>=h:m+=1
        x,y=v[(q+s*m)%80],v[(q+s*(m+1))%80];t+=m+(x-h)/(x-y)
    return t
def amp(w):
    try:return a.amplitude(w)
    except ValueError:return np.nan
import warnings;warnings.simplefilter('ignore')
nm=['fresh8171','C40 smooth','fresh3299','C15 rough']
A={'ordinary':rd(('exchange5_O50k01',1200),('exchange5_O50k01R1',10**9)),'exchange':rd(('exchange5_X50k01',10**9))}
for lab,d in A.items():
    k=[e for e in sorted(d) if e>250];n=k[-1]-250;print('\n',lab,'measured sweeps',4*n)
    for i in range(4):
        W=[next(s for s in d[e] if s['id']==i) for e in k];st=max(1,len(W)//400);S=W[::st];step=5000
        B={}
        for e,w in zip(k[::st],S):B.setdefault((4*(e-250)-1)//step,[]).append(w)
        o=lambda f,g:' '.join(g%np.nanmean([f(w) for w in B[b]]+[np.nan]*0) for b in sorted(B))
        print(' ',nm[i],'\n    U ',o(amp,'%.2f'),'\n    width',o(lambda w:fw(np.array(w['nv'],float)),'%.0f'),'\n    busiest%',o(lambda w:100*max(w['O'])/w['N4'],'%.1f'))
        e=len(W)
        for x,y in((e//2,e),):
            w=[dict(since=j,nv=q['nv'],O=q['O']) for j,q in enumerate(W[x:y:max(1,(y-x)//400)])]
            try:m=a.local(w,len(w)//2);print('    L last half %.3f p %.3f layers %s-%s'%(m['L'],m['p'],m['at'],m['last']),[int(round(float(np.exp(np.mean([np.log(q['O'][s%80]) for q in W[x:y:10]]))))) for s in range(m['at']-1,m['at']+9)])
            except Exception as z:print('    L:',z)
