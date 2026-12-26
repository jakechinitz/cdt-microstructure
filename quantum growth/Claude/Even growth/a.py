import subprocess,time,numpy as np
from concurrent.futures import ThreadPoolExecutor
t0=time.time()
def run(a):
    nm,r,wt,f,K,B=a;q=-2*r;w=2*np.sqrt(1-r*r);o=subprocess.run(['./two']+[str(x) for x in [K,B,q,wt/w,.4/w,0,0]+list(f)],capture_output=True,text=True).stdout.split();return nm,r,wt,w,o
L=[4/3,4/3,2/3,2/3,2/3];ev=[1]*5
if __name__!="__main__": J=[]
else: J=[('even',.85,3.5,ev,300,299),('link',.85,2.5,L,300,120),('link',.85,3.5,L,300,120),('link',.85,4.5,L,650,80),('link',.93,3.5,L,500,80),('link',.93,4.5,L,900,60),('link',.97,4.5,L,900,60),('link',.99,3,L,300,120)]
with ThreadPoolExecutor(2) as p:
    for nm,r,wt,w,o in p.map(run,J): print('%s q/edge %.2f wt %.1f: rate %s even-web rate %.3f ratio %.2f | size %s split %s lost %s norm %s %.0fs'%(nm,r,wt,o[1],w,float(o[1])/w,o[3],o[5],o[7],o[9],time.time()-t0),flush=True)
