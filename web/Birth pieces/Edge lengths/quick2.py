import time,sys;t0=time.time()
from edge import *
for n in (3,4,5,6):
    p=Problem('low',n,16+3*n+2,[(0,0,0,8)])
    for m in (.03,.1):
        x,f=p.feasible(p.sp[p.fi],m=m);S=p.total(x);a=p.mins(x);print('width',n,'->',n+1,'margin',m,'sum %.2f'%S[0],'not real',a[3],a[4],'clear',S[2],p.TM-5,' %.0fs'%(time.time()-t0),flush=True)
