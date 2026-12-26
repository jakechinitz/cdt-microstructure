import numpy as np,subprocess,sys,time
from concurrent.futures import ThreadPoolExecutor
t0=time.time()
def th(f,p,M=120):
    m=np.arange(-M,M);cl=lambda x:np.clip(x,-3,3);g=lambda x:f[np.where(x<-2,0,np.where(x>2,4,np.clip(x,-2,2)+2))]
    h=(g(m)*np.exp(1j*p)+g(-m-1)*np.exp(-1j*p))/2;H=np.diag(h,-1);return np.linalg.eigvalsh(H+H.conj().T)[-1]
def pred(f,q):
    P=np.linspace(0,np.pi/2,181);t=np.array([th(f,p) for p in P]);s=2*f[4]*np.cos(P);e=max(t[0],s[0]);Q=q*e;w=[]
    for y in (t,s):
        dy=np.gradient(y,P);i=np.nonzero((y[:-1]>=Q)&(y[1:]<Q))[0]
        w.append(max([abs(dy[j]+(dy[j+1]-dy[j])*(y[j]-Q)/(y[j]-y[j+1])) for j in i],default=0))
    return e,w
def one(a): 
    r=subprocess.run(['./two']+[str(x) for x in a],capture_output=True,text=True).stdout.split();return r
if __name__=='__main__':
    print('check even, two lines q -1.7 (exact 1.0536):',' '.join(one([260,259,-1.7,3.5/1.0536,.4,0,0,1,1,1,1,1])),flush=True)
