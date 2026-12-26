from a import *
t0=time.time();W=[1.01,1.01,.99,.99,.99]
J=[('link',.85,6,L,1700,36),('link',.93,5.3,L,1700,36),('weak 1.02',.85,4.0,W,450,449),('weak 1.02',.95,3.5,W,600,200)]
with ThreadPoolExecutor(2) as p:
    for nm,r,wt,w,o in p.map(run,J):
        s=float(o[3]);print('%s q/edge %.2f wt %.1f: ratio %.3f forecast %.3f | size %s split %s lost %s norm %s %.0fs'%(nm,r,wt,float(o[1])/w,1-(.44 if r<.9 else .55)/s**(1/3) if nm=='link' else 0,o[3],o[5],o[7],o[9],time.time()-t0),flush=True)
