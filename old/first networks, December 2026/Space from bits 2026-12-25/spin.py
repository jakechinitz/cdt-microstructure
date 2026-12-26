import numpy as np, mpmath as mp
from scipy.optimize import brentq
eta=np.diag([-1.,1,1,1])
def boost(v):
    v=np.array(v,float);v2=v@v;g=1/np.sqrt(1-v2);L=np.eye(4);L[0,0]=g;L[0,1:]=L[1:,0]=-g*v
    if v2>0:L[1:,1:]+=(g-1)*np.outer(v,v)/v2
    return L
print('TEST 23: space part g needed so that the boosted field weighs what M5 counts')
m=.02
for v in (.1,.3,.6):
    f=lambda k:np.cos(m)*np.sin(k)/np.sin(np.arccos(np.cos(m)*np.cos(k)))-v
    k=brentq(f,1e-9,1.5);count=(np.arccos(np.cos(m)*np.cos(k))+k*v)/m
    def weight(g):
        L=boost((v,0,0));h=np.diag([1.,g,g,g]);return (L.T@h@L)[0,0]*np.sqrt(1-v*v)
    print('  v %.1f: g = %.4f'%(v,brentq(lambda g:weight(g)-count,-1,3)))
mp.mp.dps=30;p=mp.mpf(2)*10**5;e=mp.mpf('.2056')
def merc(N,G):
    rm,rp=p/(1+e),p/(1-e);A=mp.matrix([[1/N(rm),-1/rm**2],[1/N(rp),-1/rp**2]]);s=mp.lu_solve(A,mp.matrix([1,1]))
    def h(t):
        r=2/((1/rm+1/rp)+(1/rm-1/rp)*mp.cos(t));F=(s[0]/N(r)-1-s[1]/r**2)/G(r);return mp.sqrt(s[1]/F)*(1/rm-1/rp)/2*mp.sin(t)
    return 42.98*(2*mp.quad(h,[mp.mpf('1e-12'),mp.pi/2,mp.pi-mp.mpf('1e-12')])-2*mp.pi)/(3*mp.pi/p)
print('  Mercury with q = 1 - a/r (area radius), first-order space part g = 1: %.2f'%merc(lambda r:1-1/r,lambda r:1+1/r))
print('TEST 24: spinning ring, field that drags (time-space part) against Einstein')
def ring(g,x,v=1e-3,R=1.,n=4000):
    H=np.zeros((4,4))
    for t in 2*np.pi*(np.arange(n)+.5)/n:
        pos=R*np.array([np.cos(t),np.sin(t),0]);u=v*np.array([-np.sin(t),np.cos(t),0]);L=boost(u)
        d=x-pos;d1=np.sqrt(d@d-(np.cross(d,u))@(np.cross(d,u)))
        H+=L.T@np.diag([1.,g,g,g])@L/d1/n
    return H
for X in ((20.,0,0),(0,14.,14.),(5.,3.,4.)):
    x=np.array(X);r=np.linalg.norm(x);J=np.array([0,0,1e-3]);
    far=-2*np.cross(J,x)/r**3   # Einstein, far away: h0i = -2G (J x r)/r^3, with a = 2G m = 1 -> G m = 1/2
    far=far*.5
    for g in (1,0):
        H=ring(g,x);b=H[0,1:];E=ring(1,x)[0,1:]
        print('  at %s g=%d: ratio to Einstein far formula %.3f'%(X,g,(b@far)/(far@far)))
print('TEST 25: waves from a pair')
rng=np.random.default_rng(1);n_=rng.normal(size=(3000000,3));n_/=np.linalg.norm(n_,axis=1)[:,None]
for R in (6,12,24):
    a1=a2=1.5;off=rng.uniform(-a1,a1,len(n_));hit=abs(off+n_[:,0]*R)<a2
    c=(n_[hit,0]**2).mean();print('  sheets through both, %d steps apart: link direction along the line %.3f (1 = along, 0.333 = even, 0 = across)'%(R,c))
def pair(e,al):  # al = share of the space part of shared bits that points along the line, rest across
    E=np.linspace(0,2*np.pi,20001);r=1-e*np.cos(E);dt=r;t=E-e*np.sin(E)
    X=np.array([np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E),0*E]);V=np.array([-np.sin(E),np.sqrt(1-e*e)*np.cos(E),0*E])/r
    n=X/r;U=1/r;I3=np.eye(3)
    S=np.einsum('it,jt->ijt',V,V)-U*(al*np.einsum('it,jt->ijt',n,n)+(1-al)/2*(I3[:,:,None]-np.einsum('it,jt->ijt',n,n)))
    Q=np.einsum('it,jt->ijt',V,V)-U*np.einsum('it,jt->ijt',n,n)
    w=dt/dt.sum();mean=lambda f:(f*w).sum(-1)
    fl=lambda S:S-mean(S)[...,None]
    S,Q=fl(S),fl(Q);p1=(S[0,0]-S[1,1])/2;q1=(Q[0,0]-Q[1,1])/2
    return mean(p1*q1)/mean(q1*q1),np.sqrt(mean(((S-Q)**2).sum((0,1)))/mean((Q**2).sum((0,1))))
for e in (0.,.6):
    for al,nm in ((0.,'across (as the sheets have it)'),(1.,'along')):
        print('  orbit %.1f, %s: strength %.2f of the quadrupole formula, left over that no two-kind wave can carry %.2f'%((e,nm)+pair(e,al)))
