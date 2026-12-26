"""Separate effects of count granularity in a uniform expansion and low spatial resolution in a nonuniform one."""
from moving import *
import time
def coshin(t,h=.85):
    return (np.cosh(1.5*t)+h*np.sinh(1.5*t))**(2/3)
def evolve_mode(A,Y,h):
    f,g=Y
    c,s=np.cos(omega*h/A),np.sin(omega*h/A)
    return c*f+s*g/(omega*A**2),-s*f*omega*A**2+c*g
def benchmark():
    Y=1.+0j,-1j*omega;Z=[Y[0]]
    for i in range(10000):
        Y=evolve_mode(coshin((i+.5)/10000),Y,.0001)
        if i%100==99:Z.append(Y[0])
    return np.array(Z)
def uniform(k0,ref,T=1.,build=False):
    d,k=run(4,k0,T=T,start='uniform')
    if build:
        x=pos(k[0])%1;z=start(x);G=both(mesh(k[0]));C=4*(8*k0/3)**2
    Y=1.+0j,-1j*omega
    rows=[]
    for i,new in enumerate(k):
        if i:
            a=k[i-1,0,0,0]/k0
            Y=evolve_mode(a,Y,.01)
            if build:
                step(z,G,.01,C)
                if np.any(k[i-1]!=new):
                    x,z=remap(k[i-1],new,x,z);G=both(mesh(new))
        if i%25==0:
            r=dict(t=i/100,k=int(new[0,0,0]),count_vs_continuous=abs(Y[0]/ref[i]-1))
            if build:
                phase=np.exp(2j*np.pi*(x[:,0]-x[:,1]))
                for key,f in [('wave_vs_count',Y[0]),('wave_vs_continuous',ref[i])]:
                    q=(f*phase).real
                    r[key]=np.linalg.norm(z[0]-q)/np.linalg.norm(q)
                print(k0,r,flush=True)
            rows.append(r)
    return rows
if __name__=='__main__':
    o=dest('isolate');ref=benchmark()
    save(o/'timing.json',{n:uniform(n,ref) for n in [2,3,4,5,8,16,32,64,128]})
    save(o/'uniform3.json',uniform(3,ref,1.,True))
    save(o/'mixed5.json',actual(4,5,.5,np.load(spec)['ref']))
