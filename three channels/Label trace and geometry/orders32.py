"""Read-only identity for the same 80k window used to select the two 32k starts."""
import numpy as np, json, hashlib,psutil
from pathlib import Path
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
base=Path(r'C:\cdt_phase_test\ordinary3_Grown32k01\measurement')
def signed(y,m):
    z=np.log(y)
    return float(100*np.mean(((z-(np.roll(z,1)+np.roll(z,-1))/2)*(-1.)**np.arange(40))[m]))
def frame(q,r):
    i,t=q['v'].T
    v=q['p'][:,1:6].astype('int64')
    clock=t[v]
    first=clock[:,0]
    prev=((clock-first[:,None])%40==39).any(1)
    start=(first-prev)%40
    low=clock==start[:,None]
    assert (low | (clock==(start[:,None]+1)%40)).all()
    a=np.bincount(v[low],minlength=len(i)); b=np.bincount(v[~low],minlength=len(i))
    n=low.sum(1)
    d=np.bincount(v[low & (n==4)[:,None]],minlength=len(i))
    assert np.array_equal(d,np.bincount(v[(~low) & (n==1)[:,None]],minlength=len(i)))
    N=np.bincount(start[n==4],minlength=40)
    assert (N*2).tolist()==r['V'] and min(d)>0
    def high(y):
        return np.lexsort((i,-y,t))[np.cumsum(r['nv'])-r['nv']]
    p=a+b; h=high(p);g=high(d)
    assert p[h].tolist()==r['O']
    mask=N>.35*N.max();m=mask&np.roll(mask,1)&np.roll(mask,-1)
    assert m.any()
    values=dict(peak=p[h],intrinsic=d[h],factor=p[h]/d[h],spatialmax=d[g],outgoing=a[h],incoming=b[h],volume=N)
    z={k:signed(y,m) for k,y in values.items()}
    assert abs(z['peak']-z['intrinsic']-z['factor'])<1.e-9
    z['n']=int(m.sum())
    z['same']=int((g[m]==h[m]).sum())
    return z
def main():
    out=[]
    for t in range(101000,180001,1000):
        folder=base/f'block_{t:08d}'
        info=json.loads((folder/'verified.json').read_text())
        assert info['epoch']==t
        for j,item in enumerate(info['items']):
            path=folder/item['file']
            assert hashlib.sha256(path.read_bytes()).hexdigest()==item['sha256']
            with np.load(path,allow_pickle=False) as q:
                out.append(dict(web=j+1,t=t,**frame(q,item['state'])))
    for j in [1,2]:
        for end in [120000,140000,160000,180000,0]:
            d=[x for x in out if x['web']==j and (end==0 or end-20000<x['t']<=end)]
            z={k:round(float(np.mean([x[k] for x in d])),2) for k in list(d[0])[2:-2]}
            print(j,end,z,sum(x['same'] for x in d),sum(x['n'] for x in d))
    return out
if __name__=='__main__':print('checked',len(main()))
