"""Independent first variations of the angle action on a six-triangle base star.
Each triangle has two independent rectangular translated dimensions B,C.
Branches from Euclidean time. Use the product form for hinge areas, not the PDE."""
from layers import *
from scipy.interpolate import CubicSpline
from cmath import sqrt,asin,log
from itertools import combinations
from functools import lru_cache
def geom(s):
    a,b,c=s # squared sides 01,12,20
    e=(a+c-b)/2
    return e,sqrt(a*c-e*e)
def angles(s,B,C):
    e,D=geom(s)
    a,b,c=s
    th=-1j*log((e+1j*D)/(sqrt(a)*sqrt(c)))
    def gram(X,Y):
        x=X[1]-X[0];y=X[2]-X[0]
        u=Y[1]-Y[0];v=Y[2]-Y[0]
        return (c*x*u-e*(x*v+y*u)+a*y*v)/D**2
    def flank(i,X):
        q=(s[i]+s[i-1]-s[(i+1)%3])/2
        return 2*asin((((X[(i+1)%3]-X[i])*q/s[i]-(X[i-1]-X[i]))*sqrt(s[i])/D)/sqrt(4+gram(X,X)))
    L=[flank(i,X) for i in range(3) for X in (C,B)]
    L.append(-4*asin(gram(B,C)/sqrt(4+gram(B,B))/sqrt(4+gram(C,C))))
    return th,L
def areas(s,B,C):
    A=[];aug=[]
    for i in range(3):
        j=(i+1)%3
        for X,Y in ((B,C),(C,B)):
            A.append((X[i]+X[j])/2*sqrt(s[i]+((Y[i]-Y[j])/2)**2))
        aug.append(s[i]+((B[i]-B[j])**2+(C[i]-C[j])**2)/4)
    A.append(geom(aug)[1]/2)
    vol=geom(s)[1]*(sum(B)*sum(C)+sum(x*y for x,y in zip(B,C)))/24
    return A,vol
def star(Y,h,dt,eps=1.e-11):
    # center and ring in x,t. Avoid null edges, all time diagonals spacelike.
    dirs=((0,0),(1,0),(1,1),(0,1),(-1,0),(-1,-1),(0,-1))
    def one(i,j):
        x,t=dirs[i];u,v=dirs[j]
        dx=(u-x)*h;dv=(v-t)*dt
        # geodesic interval to leading midpoint order
        A=np.exp(Y((x+u)/2,(t+v)/2)[0])
        return complex(A*A*dx*dx-dv*dv,eps*dv*dv)
    points=[Y(x,t) for x,t in dirs]
    B=[float(h*np.exp(y[1]+y[2])) for y in points]
    C=[float(h*np.exp(y[1]-y[2])) for y in points]
    triangles=[]
    deficit=2*np.pi
    for i in range(1,7):
        j=i%6+1;idx=(0,i,j)
        s=[one(0,i),one(i,j),one(j,0)]
        b=[B[t] for t in idx];c=[C[t] for t in idx]
        th,angles_i=angles(s,b,c)
        deficit-=th
        triangles.append((i,j,s,b,c,angles_i))
    # Schlaefli variation: hold all angles fixed. Change lengths of each
    # outgoing edge independently. Width variations are logarithmic.
    def act(q,d):
        z=deficit*B[0]*C[0]*(1+d if q in (0,4) else 1)
        for i,j,s,b,c,l in triangles:
            ss=s.copy();bb=b.copy();cc=c.copy()
            if q==0:bb[0]*=1+d
            if q==4:cc[0]*=1+d
            if q==i and q<=3:ss[0]+=d*h*h
            if q==j and q<=3:ss[2]+=d*h*h
            A,V=areas(ss,bb,cc)
            z+=sum(w*x for w,x in zip(l,A))-3*V
        return z
    S=h*dt*B[0]*C[0]*np.exp(points[0][0])
    d=1.e-5
    return np.array([(act(q,d)-act(q,-d))/(2*d*S) for q in range(5)])
def fields(name,n,t):
    dx=2*np.pi/n
    with np.load(here/'A'/(name+str(n)+'.npz')) as z:
        raw=z[str(t)]
    @lru_cache(None)
    def at(d):
        N=max(1,int(np.ceil(abs(d)/(.44*dx))))
        y=raw.copy()
        for _ in range(N):y=step(y,d/N,dx,3.)
        return CubicSpline(dx*np.arange(n+1),np.hstack((y[:3],y[:3,:1])),axis=1,bc_type='periodic')
    return at
def check(name,n,t):
    at=fields(name,n,t)
    rows=[]
    for m in (64,128,256,512,1024):
        h=2*np.pi/m
        dt=.37*h
        def sample(x0):
            return star(lambda x,r:at(dt*r)(x0+h*x),h,dt)
        out=np.array([sample(x) for x in np.arange(15)*2*np.pi/15+.13])
        rms=np.sqrt(np.mean(abs(out)**2,axis=0))
        if name=='uniform': assert abs(rms[0]-rms[4])<1.e-7
        print(name,t,m,'RMS',np.round(rms,8),'max real',abs(out.real).max(),flush=True)
        rows.append(dict(case=name,t=t,m=m,**dict(zip(('B','space','diag','time','C'),rms)),maxabs=abs(out).max(),real=abs(out.real).max()))
    return rows
if __name__=='__main__':
    data=[]
    for name,t in (('uniform',.5),('mixed',0.),('noisy',.5),('rate',1.)):
        data+=check(name,2048,t)
    write(here/'stars.csv',data)
