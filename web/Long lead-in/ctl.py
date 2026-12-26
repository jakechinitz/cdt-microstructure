from long2 import *
import long2
print('# dark energy changed');rep('A at rest',.004,50,200,60,0,M=280);rep('A at rest',.002,50,200,30,0,M=280)
print('# unfinished births at the end changed');rep('A at rest',.003,50,200,20,0,M=280);rep('A at rest',.003,50,200,80,0,M=280)
print('# duration NOT summed but fixed (as with a kept total)')
for f in (.8,1.25):
    T=f*np.log(4)/.003;R=Run(.003,50,T,195,0,dt=T/280,n1=200).solve(steps=16,outer=3);x=R.x.real;s=R.ts;rate=np.gradient(np.log(x),s)/.003;q=(60,85,100,120,140,160,180);print('  time %.0f: rate / H at sizes'%T,q,[round(float(np.interp(z,x,rate)),2) for z in q],'smallest birth rate %.3f'%(R.r.real.min()/R.dt))
