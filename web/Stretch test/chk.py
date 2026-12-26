import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..'))
import sys;sys.path.insert(0,_R+'/web/Birth pieces/Edge lengths/rest')
from ruleD2 import *
def look(n,D,p):
    TM=30+4*n+D;w=History(n,TM,[(0,0,0,8)]+([(p[0],p[1],p[2],8+D)] if p else []));t=w.ticks();c=collections.Counter(t.values());r=run(n,TM,[(0,0,0,8)]+([(p[0],p[1],p[2],8+D)] if p else []))
    print(n,'gap',D,p,'| events per tick',[c[k] for k in range(6,TM-3,2)],'| cost',r['S'],'bent ticks',r['bent'],'end',r['end'],'nopath',r['nopath'],'multi',r['multi'],flush=True)
look(4,0,None)
for D,p in ((0,(1,1,3)),(0,(2,2,2)),(0,(0,0,1)),(0,(1,1,1)),(2,(2,2,3)),(2,(0,0,3)),(4,(3,3,3))): look(4,D,p)
