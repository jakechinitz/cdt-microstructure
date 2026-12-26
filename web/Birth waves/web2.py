import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..'))
import sys;sys.path.insert(0,_R+'/web/Birth pieces/Edge lengths/rest')
from ruleD2 import *
n=int(sys.argv[1]);one={4:11.617,5:8.839,6:4.250};step=1.4548;out=[]
rng=np.random.default_rng(n)
for D in (0,1,2,4,6,8,11,14):
    v=[]
    for r in range(2):
        a=(0,0,0,8);p=[int(x) for x in rng.integers(n,size=3)];b=(p[0],p[1],p[2],8+D)
        res=run(n,30+4*n+D,[a,b]);v.append(res['S']-one[n]-one[n+1])
        assert res['notreal']==0
        if time.time()-t0>100: break
    out.append((D,np.mean(v)));print('box',n,'ticks apart',D,'extra',np.round(v,2),' %.0fs'%(time.time()-t0),flush=True)
    if time.time()-t0>100: break
d=np.array(out);I=np.trapezoid(d[:,1],d[:,0])*2/3
print('box',n,'sum of extra over time (both signs) %.0f'%I,'| smooth 6 L dL^2 at the mean width %.0f'%(6*step**3*(n+1)))
