import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..'))
import sys;sys.path.insert(0,_R+'/web/Birth pieces/Edge lengths/rest')
from ruleD2 import *
n=int(sys.argv[1]);part=int(sys.argv[2]);gaps=[int(x) for x in sys.argv[3].split(',')];lim=float(sys.argv[4]);one={3:12.58,4:11.617,5:8.839}
J=[]
for D in gaps:
    c=collections.defaultdict(list)
    for p in itertools.product(range(n),repeat=3): c[tuple(sorted(p+((D-sum(p))%n,)))].append(p)
    J+=[(D,len(v),v) for v in c.values()]
def one2(D,p): r=run(n,30+4*n+D,[(0,0,0,8),(p[0],p[1],p[2],8+D)]);return r['S']-one[n]-one[n+1],r['notreal']
if part==0 and n==3:
    v=[x for x in J if x[0]==2][1][2];print('# same kind of spot, three members',[round(one2(2,v[i])[0],3) for i in (0,len(v)//2,-1)],flush=True)
for q,(D,m,v) in enumerate(J):
    if q%2!=part: continue
    if time.time()-t0>lim: print('# stopped',D,m);continue
    e,b=one2(D,v[0]);print(n,D,m,round(e,3),b,flush=True)
