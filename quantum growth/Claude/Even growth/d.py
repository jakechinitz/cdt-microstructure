import a,subprocess,time,numpy as np
from concurrent.futures import ThreadPoolExecutor
t0=time.time()
def run(x):
    nm,r,wt,f,K,B=x;q=-2*r;w=2*np.sqrt(1-r*r);o=subprocess.run(['./lap']+[str(z) for z in [K,B,q,wt/w,.4/w,0,0]+list(f)],capture_output=True,text=True).stdout.split();return nm,r,wt,w,o
J=[('even web',.85,3.5,a.ev,300,299),('link+rest',.85,2.5,a.L,300,299),('link+rest',.85,3.5,a.L,300,299),('link+rest',.85,4.5,a.L,600,330),('link+rest',.93,3.5,a.L,480,300)]
with ThreadPoolExecutor(2) as p:
    for nm,r,wt,w,o in p.map(run,J): print('%s q/edge %.2f wt %.1f: rate/even %.2f | size %s split %s lost %s norm %s %.0fs'%(nm,r,wt,float(o[1])/w,o[3],o[5],o[7],o[9],time.time()-t0),flush=True)
