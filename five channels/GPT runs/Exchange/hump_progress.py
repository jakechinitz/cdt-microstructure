"""Read-only exploratory window diagnostics for 80-layer ordinary and exchange histories."""
from watch_O50k01R1 import ready,new,monitor,folders,first
import numpy as np
from itertools import islice
def profile(v):
    p=v/v.sum(1,keepdims=True)
    width=1/(p*p).sum(1)
    quarter=np.lib.stride_tricks.sliding_window_view(np.c_[p,p[:,:19]],20,axis=1).sum(2).max(1)
    modes=abs(np.fft.rfft(p,axis=1))
    assert np.all(quarter>=.25-1e-10)
    return np.array([width,100*quarter,modes[:,1],modes[:,2],np.argmax(modes[:,1:],axis=1)+1]).T
def report(rows,targets):
    x=np.array([[next(s['V'] for s in r['slots'] if s['id']==j) for j in range(4)] for r in rows])
    assert x.shape==(len(rows),4,80)
    y=np.stack([profile(x[:,j]) for j in range(4)],axis=1)
    print('Sweeps | effective layers, fullest contiguous quarter (%), first and second Fourier amplitudes, most frequent dominant harmonic')
    print('Order: fresh8171, fresh3299, inherited C40, inherited C15')
    for t in targets:
        b=y[t//4-500:t//4]
        print(t,' | '.join('%.2f %.2f %.3f %.3f %d'%(*np.mean(b[:,j,:4],axis=0),np.bincount(b[:,j,4].astype(int)).argmax()) for j in [0,2,1,3]))
if __name__=='__main__':
    r=ready()[first:1200]+list(monitor.stream(new,1200))
    assert all(s['epoch']==i+first+1 for i,s in enumerate(r))
    targets=list(range(5000,4*len(r)+1,5000))
    if targets[-1]!=4*len(r):targets.append(4*len(r))
    print('Ordinary, trailing 2k means')
    report(r,targets)
    print('Exchange by walker, includes helpers, trailing 2k means')
    report(list(islice(monitor.stream(folders[0],first),len(r))),targets)
