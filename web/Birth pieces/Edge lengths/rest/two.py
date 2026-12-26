from ruleD2 import *
import numpy as np
for nm,n,v in (('fewest-links rule',[3,4,5,6,7],[12.584,11.617,8.839,4.25,-2.148]),('this morning, just-real lengths',[3,4,5,6],[13.21,14.86,15.35,14.71]),('GPT ticks-only',[3,4,5,6],[-81.66,-241.45,-506.08,-899.08])):
    n=np.array(n);v=np.array(v);c=np.polyfit(n,v,2);print(nm,'second steps',np.round(np.diff(v,2),3),'| fit %.3f n^2 + %.2f n + %.2f'%tuple(c),'worst miss %.3f'%abs(np.polyval(c,n)-v).max(),'| at width 20: %.0f'%np.polyval(c,20))
one={4:11.617,5:8.839,6:4.25}
for nm,sp in (('same event',[(0,0,0,8),(0,0,0,8)]),('next door, one tick later',[(0,0,0,8),(1,0,0,9)]),('same tick, apart',[(0,0,0,8),(2,2,0,8)]),('inside unfinished edge',[(0,0,0,8),(2,1,3,11)])):
    for n in (4,5):
        r=run(n,26+4*n,sp);print(nm,'|',n,'->',n+2,'sum %.2f'%r['S'],'not real',r['notreal'],'unique',r['multi']==0,'no path',r['nopath'],'clear',r['bent'][1:],r['end'],' %.0fs'%(time.time()-t0),flush=True)
        if time.time()-t0>95: raise SystemExit
