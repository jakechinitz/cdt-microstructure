import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..'))
import sys;sys.path.insert(0,_R+'/web/Birth pieces/Edge lengths/rest')
from ruleD2 import *
n=4;one={4:11.617,5:8.839}
for D in (5,6,7):
    c=collections.defaultdict(list)
    for p in itertools.product(range(n),repeat=3): c[tuple(sorted(p+((D-sum(p))%n,)))].append(p)
    for v in c.values():
        if time.time()-t0>150: print('# stopped',D,len(v));continue
        p=v[0];r=run(n,30+4*n+D,[(0,0,0,8),(p[0],p[1],p[2],8+D)]);print(n,D,len(v),round(r['S']-one[n]-one[n+1],3),r['notreal'],flush=True)
