"""Exploratory volume-profile test. Use the matched, fixed-k4 ordinary runs only.
No switch, termination logic or simulated updates. Compare with inherited profiles,
which are empirical references only. Observations within a run are correlated.
"""
from ordinary200k import dest,src,monitor,first,stop,check
from hump_progress import profile
import numpy as np

def fractions(x):
    a=np.array(x,dtype=float)
    return a/a.sum(axis=-1,keepdims=True)

def centered_template(x):
    # Align the circular center of volume, without stretching the horizontal axis.
    k=np.arange(80)
    loc=np.rint(np.angle(x@np.exp(2j*np.pi*k/80))*80/(2*np.pi)).astype(int)
    return np.take_along_axis(x,(loc[:,None]+k)%80,axis=1).mean(axis=0)

def distance(x,t):
    # Optimize over the arbitrary origin and orientation of the periodic layers.
    all_forms=np.stack([np.roll(z,i) for z in (t,t[::-1]) for i in range(80)])
    return np.array([np.min(abs(all_forms-v).sum(1))/2 for v in x])

def snapshots(path,lo,hi):
    for r in monitor.stream(path,first+lo//4):
        k=(r['epoch']-first)*4
        if k>hi:break
        if k%200==0:
            check(not r['swaps'],'exchange in ordinary stream')
            yield k,{s['id']:s['V'] for s in r['slots']}

def main():
    controls=list(snapshots(src,25000,50000))
    check(len(controls)==125 and controls[-1][0]==50000,'incomplete controls')
    c=[fractions([z[j] for _,z in controls]) for j in (1,3)]
    t=[centered_template(x) for x in c]
    for j in (0,1):
        print('Control',j,'against other, percent',round(100*distance(c[j],t[1-j]).mean(),2))
    rows=list(snapshots(dest,50000,200000))
    check(all(k==50200+200*i for i,(k,z) in enumerate(rows)),'gap')
    for j in (0,2):
        x=fractions([z[j] for _,z in rows])
        y=np.column_stack([profile(x)[:,:3],100*distance(x,t[0]),100*distance(x,t[1])])
        print('ID',j,'end sweep, effective layers, fullest 20 percent, first harmonic, distance percent to C40 and C15')
        for k in range(125,len(y)+1,125):
            print(rows[k-1][0],np.round(y[k-125:k].mean(0),3))

if __name__=='__main__':main()
