import numpy as np
from loops import *
from loops3 import I,J
b=np.log(2)/(2*np.pi);rng=np.random.default_rng(8)
def pack(g):
    T={k:-v for k,v in table(g).items()};return np.array(list(T)),np.array(list(T.values()))
def Ks(p,q):return np.einsum('nk,kij->nij',np.exp(1j*q@p[0].T),p[1])
def inertia(k,zero=1e-9):
    w=np.linalg.eigvalsh(k);c={}
    for x in zip((w>zero).sum(1),(w<-zero).sum(1)):x=tuple(map(int,x));c[x]=c.get(x,0)+1
    return c
E,g=metric(1/3,True);P=pack(g);q=rng.uniform(-np.pi,np.pi,(4000,4))
# 0
Pc=pack(np.eye(4));kc=Ks(Pc,q);print('0. cubic grid: costs +/-',inertia(kc),' five eliminated lengths alone',inertia(kc[:,J][:,:,J]));k0=Ks(P,q);print('   four-link web: costs',inertia(k0),' five eliminated',inertia(k0[:,J][:,:,J]),' (sign: minus = suppressed)')
# 1
a={}
for S,Tt,*_ in HINGES:a[(bin(S).count('1'),bin(Tt).count('1'))]=area2(S,Tt,g)
print('1. squared areas in ratio',{k:round(v/a[(1,1)]*2,6) for k,v in a.items()},' so areas sqrt2 : sqrt3 : 2')
for c in (.2,1/3,.7,1.,2.):
    _,gg=metric(c,True);print('   tick length %.2f: area(1,3)/area(2,2) = %.6f'%(c,np.sqrt(area2(1,14,gg)/area2(3,12,gg))),end=';')
print(' always sqrt3/2')
# 2. numbers fixed: sum A0 delta(l). second derivative by brute force on one closed piece of geometry against -sum dA d(delta)
def simplex(l2):                      # areas and wedge angles of a 4-simplex from squared lengths
    G=np.array([[.5*(l2[0,i]+l2[0,j]-l2[i,j]) for j in range(1,5)] for i in range(1,5)]);V=np.vstack([np.zeros(4),np.linalg.cholesky(G)]);A=[];t=[]
    for h in __import__('itertools').combinations(range(5),3):
        o=[i for i in range(5) if i not in h];F=np.array([V[h[1]]-V[h[0]],V[h[2]]-V[h[0]]]);A.append(.5*np.sqrt(np.linalg.det(F@F.T)));pr=lambda x:x-F.T@np.linalg.solve(F@F.T,F@x);x,y=(pr(V[i]-V[h[0]]) for i in o);t.append(np.arccos(x@y/np.sqrt((x@x)*(y@y))))
    return np.array(A),np.array(t)
v=np.array(verts((0,0,0,0),(0,1,2,3)),float);l2=np.array([[(x-y)@g@(x-y) for y in v] for x in v]);R=rng.normal(size=(5,5));R=(R+R.T)*(1-np.eye(5));e=1e-3
A0,t0=simplex(l2);Ap,tp=simplex(l2+e*R);Am,tm=simplex(l2-e*R);print('2. one piece: numbers fixed, second change of -sum A0 theta = %.5f ; smooth areas, second change = %.5f'%(-A0@(tp+tm-2*t0)/e**2,-(Ap@tp+Am@tm-2*A0@t0)/e**2))
# 3a least spread: response d<N>/da
def resp(a,s,h=1e-4):
    N=np.arange(-60,61);m=lambda a:np.average(N,weights=np.exp(-(N-a)**2/(2*s*s)));return (m(a+h)-m(a-h))/(2*h)
print('3a. spread, worst and best response to a small ripple (1 = Einstein)')
for s in (.1,.2,.3,.4,.5,.6,.64,.7,.75,1.):
    r=[resp(x,s) for x in np.linspace(0,1,41)];print('    %.2f  %.4f .. %.4f'%(s,min(r),max(r)))
# 3b spread adds b^2 s^2 delta^2/2 per loop. In units: K + t * area(1,1) * sum delta* delta , t = b s^2 / N, N = channels in the smallest triangle
Dl=[]
for S,Tt,edges,r,n in HINGES:
    if max(abs(r))<1e-12:continue
    Dl.append((np.array([ix[m] for m,y in edges]),np.array([y for m,y in edges]),-np.sqrt(area2(S,Tt,g)/np.linalg.det(g))*r))
def DD(q):
    o=np.zeros((len(q),15,15),complex)
    for c,y,r in Dl:
        d=np.zeros((len(q),15),complex);ph=np.exp(1j*q@y.T)*r
        for j,m in enumerate(c):d[:,m]+=ph[:,j]
        o+=d.conj()[:,:,None]*d[:,None,:]
    return o
D=DD(q);A11=.5*np.sqrt(a[(1,1)])
# only the 11 costs that are not relabelings: project
def good(q,k,D,t):
    m=k+t*A11*D;return inertia(m)
lo,hi=0.,10.
for _ in range(30):
    t=(lo+hi)/2;c=good(q,k0,D,t)
    if set(c)=={(1,10)}:lo=t
    else:hi=t
print('3b. pattern 10/1 at every wavelength as long as t = b s^2/N <',round(lo,4),' that is spread s <',round(np.sqrt(lo/b),3),'* sqrt(N)')
print('    just above it',good(q,k0,D,lo*1.2))
print('    long waves: extra term / Einstein for gravity waves, worst of 200 directions')
for eps in (.8,.4,.2,.1,.05):
    x=rng.normal(size=(200,4));x*=eps/np.linalg.norm(x,axis=1)[:,None];kk=Ks(P,x);d=DD(x)*A11;w=0
    for k,dd in zip(kk,d):
        ev,U=np.linalg.eigh(k);U=U[:,ev<-1e-9];ev=ev[ev<-1e-9];M=(U.conj().T@dd@U)/np.sqrt(np.outer(-ev,-ev));w=max(w,np.linalg.eigvalsh(M)[-1])
    print('    wave size %.2f : %.4f * t'%(eps,w))
# 4
print('4. the paper: s^2 = pi N/(8 ln2 x), x = frequency * sqrt(N A_ch). gap error = 1/(16 s^2) = b x/N')
for N in (16384,65536,262144):print('    N %d x 0.2 : %.9f'%(N,1-b*.2/N))
for x in (1.,.5,.2):print('    N=1, x %.1f: spread %.2f, staircase left %.1e, t = 1/(16x) = %.3f'%(x,np.sqrt(np.pi/(8*np.log(2)*x)),8*np.pi**2*np.pi/(8*np.log(2)*x)*np.exp(-2*np.pi**2*np.pi/(8*np.log(2)*x)),1/(16*x)))
