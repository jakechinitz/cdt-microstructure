from both2 import *
for nm,past,g,T in (('steady past at the right rate',1.,20.,462),('steady past, half',.5,20.,466),('at rest',0,60.,474)):
    for M in (120,200):
        R=Two(.003,50,T,195,past,dt=T/M,n1=200).solve(g,outer=2,steps=30);x=R.x.real;s=R.ts;rate=np.gradient(np.log(x),s)/.003;q=(60,85,100,120,140,160,180)
        print(nm,'g',g,'steps',M,'left %.0e'%R.err,'| birth rate %.2f to %.2f a link | rate / H'%(R.r.real.min()/R.dt,R.r.real.max()/R.dt),[round(float(np.interp(z,x,rate)),2) for z in q],'%.0fs'%(time.time()-t0),flush=True)
