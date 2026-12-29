"""Diagnostic on archived configurations only. Compare incident pieces, neighbours and per-layer leaders."""
from pathlib import Path
import os,ctypes,sys,json,gzip,itertools
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
import numpy as np
from collections import Counter
from itertools import combinations
base=Path(__file__).resolve().parent
W=Path('C:/cdt_phase_test/r5_200k_2026-12-27')
H=W.parent/'large_volume_2026-12-08/runs'
def path(n,s):
    if n.startswith('C'):return W/n/'archive'/f'{800800+s}.json' if s else W/n/'pilot.json'
    d=H/n
    return d/'snapshots'/f"state_{int((d/'start_sweep.txt').read_text())+s}.json.gz" if s else d/json.loads((d/'cfg.json').read_bytes())['input']
def load(p):
    with (gzip.open if p.suffix=='.gz' else open)(p,'rb') as f:
        b=bytearray()
        while True:
            i=len(b)
            x=f.read(2**20)
            if not x:raise ValueError(p)
            b.extend(x)
            stop=b.find(b'"nbr"',max(0,i-12))
            if stop>=0:break
    T=b.index(b'"pent"')
    times=json.loads(b[b.index(b'{',b.index(b'"vtime"')):b.rindex(b'}',0,T)+1])
    v=np.array(list(times),dtype=np.int64)
    order=v.argsort()
    v=v[order]
    t=np.array(list(times.values()),dtype=np.int16)[order]
    i=b.index(b'{',T)+1
    end=b.rindex(b'}',0,stop)
    z=[]
    while i<end:
        k=b.find(b']',i+900000,end)
        if k<0:k=end-1
        z.append(np.asarray(list(json.loads(b'{'+b[i:k+1]+b'}').values()),dtype=np.int64))
        i=k+2
    a=np.concatenate(z)
    j=v.searchsorted(a)
    assert np.array_equal(v[j],a)
    return v,t,j
def frame(n,s,leaders):
    v,t,j=load(path(n,s))
    q=t[j]
    cnt=(q[:,:,None]==q[:,None,:]).sum(axis=2)
    assert np.all((cnt==1).sum(axis=1)+(cnt==2).sum(axis=1)//2==1)
    roles=np.stack([np.bincount(j[cnt==k],minlength=len(v)) for k in (1,4,2,3)],axis=1)
    O=roles.sum(axis=1)
    assert O.min()>=8
    top=O.argsort()[::-1]
    if leaders is None:leaders=list(map(int,v[top[:10]]))
    mask=np.isin(j,v.searchsorted(leaders))
    out={}
    for h in leaders:
        pos=v.searchsorted(h)
        if pos==len(v) or v[pos]!=h:continue
        a=j[(j==pos).any(axis=1)]
        assert len(a)==O[pos]
        e=Counter(map(int,v[a[a!=pos]]))
        cells={tuple(row) for row in np.sort(v[a],axis=1).tolist()}
        out[h]=(e,cells)
    peak={};summary=[]
    for k in range(80):
        ids=top[t[top]==k]; p=ids[0]
        peak[k]=int(v[p])
        summary.append([k,int(v[p]),int(O[p]),*map(int,roles[p]),int(O[ids[1]])])
    return leaders,out,peak,dict(s=s,N4=len(j),N41=int(roles[:,0].sum()),peak=summary)
def match(A,B):
    rows=[]
    for h,(e,cells) in A.items():
        f,d=B.get(h,(Counter(),set()))
        common=e.keys()&f.keys()
        row=[h,len(e),len(f),len(common),len(cells),len(d),len(cells&d),sum((e&f).values()),sum(e.values()),sum(f.values())]
        for k in [4,10,20,50,100]:
            l=[x for x in e if e[x]>=k]
            row.extend([len(l),sum(x in f for x in l)])
        rows.append(row)
    return rows
def process(n,steps):
    leaders=None; a={}; lines=[]
    for s in steps:
        leaders,out,peak,desc=frame(n,s,leaders)
        for label,ref in a.items():
            desc[label]=match(ref[0],out)
            desc[label+'_same_layer_leader']=[k for k in peak if ref[1][k]==peak[k]]
        lines.append(desc)
        a['prev']=(out,peak)
        if s==steps[0]:a['start']=(out,peak)
    return lines
if __name__=='__main__':
    for n in ['C15B','C40','C15','C40B','M64','R64','H4','H3','H1','H2']:
        steps=range(0,150001,10000) if n.startswith('C') else ([0,10000,150000,300000] if n.endswith('64') else [10000,150000,550000])
        lines=process(n,steps)
        with (base/('turn_'+n+'.json')).open('x') as f:json.dump(lines,f)
        print(n,lines[-1]['start'][0],flush=True)
