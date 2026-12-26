src=open('calmcap.py').read();exec(src[:src.index("print('rate / H at sizes")])
import numpy as np
# strength too small: at most 0.35 rows a link, needed 0.6 at size 200 ; duration given, long enough to be possible at all
for g,T in ((.35,700.),((8e-6,),700.)):
    R=solve(.003,50,200,195,T,0,g,180);x=R.x;s=R.ts;rate=np.gradient(np.log(x),s)/.003;q=(60,85,100,120,140,160,180);print('strength',g,'time',T,'left %.0e'%R.err,'rate / H at sizes',q,[round(float(np.interp(z,x,rate)),2) for z in q])
