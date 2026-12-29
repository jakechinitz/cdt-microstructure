"""Exploratory agreement checks for the same 150,000 sweeps. No phase decision."""
import os,sys,ctypes
sys.dont_write_bytecode=True
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
import numpy as np
from scipy.special import ndtri
from scipy.stats import rankdata
from pathlib import Path
import json
base=Path(__file__).resolve().parent
names=['C40','C40B','C15','C15B']
def load(n):
    rows=[json.loads(s) for s in (base/(n+'_metrics.jsonl')).read_bytes().splitlines()[1:751]]
    assert [v['since'] for v in rows]==list(range(200,150001,200))
    return [[r[k] for k in ('N41','N32','N0','f','amplitude')] for r in rows]
def rhat(x):
    m,n=x.shape
    assert n%2==0
    def half(z):
        a=ndtri((rankdata(z)-.375)/(z.size+.25)).reshape(m*2,n//2)
        within=a.var(axis=1,ddof=1).mean()
        between=a.mean(axis=1).var(ddof=1)
        return float(np.sqrt(1-2/n+between/within))
    return max(half(x),half(abs(x-np.median(x))))
def summary(x):
    return dict(means=x.mean(axis=1).tolist(),pooled=rhat(x),smooth=rhat(x[:2]),rough=rhat(x[2:]))
if __name__=='__main__':
    y=np.array([load(n) for n in names])
    out={}
    for k,x in zip(('N41','N32','N0','largest fraction','instantaneous alternation'),y.transpose(2,0,1)):
        out[k]={}
        for label,s in [('50-150',250),('100-150',500)]:
            a=summary(x[:,s:])
            out[k][label]=a
            print(k,label,np.round(a['means'],4),'split R all, smooth, rough',np.round([a[t] for t in ['pooled','smooth','rough']],3))
    with (base/'mixing_check.json').open('x') as f:json.dump(out,f,indent=1)
