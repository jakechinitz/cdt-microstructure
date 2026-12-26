import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..'))
import sys;sys.path.insert(0,_R+'/web/Birth pieces/Edge lengths/rest')
from ruleD2 import *
n=int(sys.argv[1]);G=[int(x) for x in sys.argv[2].split(',')];one={3:12.58,4:11.617,5:8.839};rng=np.random.default_rng(50+n)
for s in range(40):
    for D in G:
        p=[int(x) for x in rng.integers(n,size=3)]
        try: r=run(n,30+4*n+D,[(0,0,0,8),(p[0],p[1],p[2],8+D)]);print(n,D,round(r['S']-one[n]-one[n+1],4),r['notreal'],flush=True)
        except Exception as e: print(n,D,'nan',-1,flush=True)
        if time.time()-t0>105: sys.exit()
