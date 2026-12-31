import json,os,sys,glob,numpy as np
H=os.path.expanduser('~/mnt/');sys.dont_write_bytecode=True;sys.path.insert(0,H+'anchor_128k_2026-12-17/tools')
import read_71_a4_revised as a
W=[[],[]]
for l in open(H+'ordinary3_Grown32k01/settle/profiles.jsonl'):
    if not l.endswith('\n'):break
    r=json.loads(l)
    if r['sweeps']%200==0:
        for j in(0,1):W[j].append(dict(since=r['sweeps'],**r['slots'][j]))
e=W[0][-1]['since']
for j in(0,1):
    print('web',j+1)
    for lo in range(e%20000+(0 if e%20000<1 else 0),e-19999,20000):
        w=[x for x in W[j] if lo<x['since']<=lo+20000]
        try:
            z=a.local(w,lo+10000);g=[int(np.exp(np.mean([np.log(x['O'][s%40]) for x in w]))) for s in range(z['at']-1,z['at']+9)];print('  %3d-%3dk L %.3f layers %s-%s (count from 1?) p %.2f'%(lo/1000,lo/1000+20,z['L'],z['at'],z['last'],z['p']),g)
        except Exception as q:print('  %3dk'%(lo/1000),str(q)[:50])
def top(p,i):
    z=np.load(p+'/%d.npz'%i);c=np.bincount(z['p'][:,1:6].ravel(),minlength=len(z['v']));s=z['v'][:,1]%40;return {k:(int(z['v'][:,0][s==k][np.argmax(c[s==k])]),int(c[s==k].max())) for k in range(40)},dict(zip(z['v'][:,0].tolist(),c.tolist()))
B=sorted(glob.glob(H+'ordinary3_Grown32k01/settle/block_*'));par=H+'ordinary3_Fresh16k01/measurement/block_00200000'
for i in(0,1):
    n,_=top(B[-1],i);o,od=top(par,i);h=sorted(range(40),key=lambda k:-n[k][1])[:12]
    print('web',i+1,'at',B[-1][-8:],'| layer: busiest now, its size at 16k end (0 = did not exist):',' '.join('%d:%d<-%d'%(k,n[k][1],od.get(n[k][0],0)) for k in sorted(h)))
