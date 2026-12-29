from manage import history,starts,read
from pathlib import Path
from statistics import NormalDist
import numpy as np,datetime
remote=Path('../../Free webs 2026-12-26/Whole universe/Long mixed run/data')
def convergence(x):
    h=len(x[0])//2
    Y=np.array([v for s in x for v in [s[-2*h:-h],s[-h:]]])
    def rank(a):
        _,inv,c=np.unique(a.ravel(),return_inverse=True,return_counts=True)
        r=c.cumsum()-(c-1)/2
        z=np.array([NormalDist().inv_cdf((t-.375)/(a.size+.25)) for t in r])[inv].reshape(a.shape)
        w=z.var(axis=1,ddof=1).mean()
        return np.sqrt((h-1)/h+z.mean(axis=1).var(ddof=1)/w) if w>0 else np.inf
    return max(rank(Y),rank(abs(Y-np.median(Y))))
def ess(x):
    v=x-x.mean();n=len(x);w=np.fft.rfft(v,1<<int(np.ceil(np.log2(2*n))))
    c=np.fft.irfft(abs(w)**2)[:n]
    if c[0]<=0:return 0.
    q=1.
    for j in range(1,n//2-1,2):
        p=(c[j]+c[j+1])/c[0]
        if p<0:break
        q+=2*p
    return n/q
def judge(data,arm):
    ok=True
    for title,j,k,inc in [('A',0,3,10),('distance',1,8,1),('peak',1,5,1),('unsliced',1,9,1),('points',0,2,10)]:
        a=[v[j][len(v[j])//5:,k] for v in data]
        r=convergence([v[::inc] for v in a]);e=[ess(v) for v in a]
        print(arm,title,'Rhat',round(r,4),'min ESS',round(min(e),2),'means',[round(float(v.mean()),5) for v in a])
        ok=ok and r<1.05 and min(e)>=100
    print(arm,'AGREE' if ok else 'Gate not met')
    return ok
def main():
    print(datetime.datetime.now().isoformat())
    hist={n:history(n) for n in starts}
    for n,h in hist.items():
        files=sorted(Path('data').glob(n+'_*.vol'))
        p=read(files[-1]) if files else []
        print(n,'checked',h[-1]['b'] if h else 0,'latest',p[-1][0] if p else 0,'relocations in checked blocks',sum(i['accepted'] for i in h))
    if min(len(h) for h in hist.values())<40:return
    def load(files,step):
        a=np.array([r for f in files for r in read(f)],dtype=float)
        assert np.array_equal(a[:,0],np.arange(step,100001,step))
        return a
    exts=[('vol',10),('csv',100)]
    new=[[load([d['stem']+'.'+ext for d in h],step) for ext,step in exts] for h in hist.values()]
    if not judge(new,'relocation'):return
    try:
        old=[[load(sorted(remote.glob(n+'_0*.'+ext)),step) for ext,step in exts] for n in starts]
    except (AssertionError,ValueError,IndexError):
        print('Reference is incomplete or nonconsecutive. Recheck later.');return
    if judge(old,'reference'):judge(old+new,'combined')
if __name__=='__main__':main()
