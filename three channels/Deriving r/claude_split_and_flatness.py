import numpy as np,itertools as it,math
def simp(sig,al):
    t=np.array([0]*sig[0]+[1]*sig[1]);D=np.array([[0 if i==j else (1. if t[i]==t[j] else al) for j in range(5)] for i in range(5)])
    G=np.array([[(D[0,i]+D[0,j]-D[i,j])/2 for j in range(1,5)] for i in range(1,5)]);w,v=np.linalg.eigh(G);assert w.min()>1e-12,(sig,al,w)
    return np.vstack([np.zeros(4),v*np.sqrt(w)]),t
def ang(sig,al):
    X,t=simp(sig,al);s=[0,0.];tm=[0,0.]
    for h in it.combinations(range(5),3):
        o=[i for i in range(5) if i not in h];B=np.array([X[h[1]]-X[h[0]],X[h[2]]-X[h[0]]]).T;Q,_=np.linalg.qr(B)
        p=[(X[i]-X[h[0]])-Q@(Q.T@(X[i]-X[h[0]])) for i in o];th=math.acos(p[0]@p[1]/np.linalg.norm(p[0])/np.linalg.norm(p[1]))
        b=s if len(set(t[list(h)]))==1 else tm;b[0]+=1;b[1]+=th
    return s,tm
q=2*math.pi/math.acos(1/3);y3=(6/q-1)/2   # N0/N41 of a slice flat on average
print('flat slice: N0/N41 = %.4f'%y3)
def cond(r):
    al=(3*r*r+1)/4;s1,t1=ang((4,1),al);s2,t2=ang((3,2),al)
    x=(2*math.pi-s1[1])/s2[1]                       # (a)
    y=((t1[1]+t2[1]*x)/(2*math.pi)-1-2*x)/2          # (b)
    b=math.log(2)/(2*math.pi);S1=(s1[1]+r*t1[1])/(2*math.pi);S2=(s2[1]+r*t2[1])/(2*math.pi)
    return x,y,S1,S2
for r in(.9,1,1.2,1.5,2,2.5,3,3.5,4,5,7,9,15,50):
    x,y,S1,S2=cond(r);print('r %.1f  N32/N41 from space faces %.4f  N0/N41 from time faces %.4f  (needs %.4f)  S41 %.4f S32 %.4f'%(r,x,y,y3,S1,S2))
rs=np.linspace(.9,60,4000);f=np.array([cond(r)[1]-y3 for r in rs]);k=np.where(f[:-1]*f[1:]<0)[0];print('solutions r =',[round(float(rs[i]-f[i]*(rs[i+1]-rs[i])/(f[i+1]-f[i])),3) for i in k])
# split
ln2=math.log(2);c={}
for r in(1,3,5,7):
    x,y,S1,S2=cond(r);c[r]=(2*r*ln2,ln2*(2*(1+r-S1)+2*(2*r-S2)))
print('ln W per layer of an unchanged slice: points, cells',{r:(round(a,3),round(b,3)) for r,(a,b) in c.items()})
print('one r=5 layer minus two r=3 layers: %.4f per point (= %.3f ln2), %.4f per cell'%(c[5][0]-2*c[3][0],(c[5][0]-2*c[3][0])/ln2,c[5][1]-2*c[3][1]))
