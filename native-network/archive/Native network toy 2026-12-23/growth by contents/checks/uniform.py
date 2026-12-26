# Uniform space, count only. Contents M keep the clock: i dpsi/dT = K psi, K = c N p^2 (hop of s cells), c = 39.635/4
import numpy as np,math
c=39.6353/4
def run(m,N0,s,T,steps=400,width=None):
    Nm=int(N0*3.2);Ns=np.arange(s,Nm,s,float);h=c*(Ns[:-1]+s/2)/s**2
    # K psi_k = -h_k(psi_{k+1}-psi_k)+h_{k-1}(psi_k-psi_{k-1}) : positive operator, zero for constant psi
    d=np.zeros(len(Ns));d[:-1]+=h;d[1:]+=h
    from scipy.linalg import eigh_tridiagonal
    w,v=eigh_tridiagonal(d,-h)
    sg=width or N0/12;M=m*N0
    # local wave number from balance: (4c N/s^2) sin^2(sp/2)=M ; phase = integral of p dN
    sn=np.sqrt(np.clip(M*s*s/(4*c*Ns),0,1));p=2/s*np.arcsin(sn);ph=np.cumsum(p)*s
    psi=np.exp(-(Ns-N0)**2/(4*sg**2)+1j*ph);psi/=np.linalg.norm(psi);a=v.T@psi;out=[]
    for t in (0,T): q=np.abs(v@(np.exp(-1j*w*t)*a))**2;out.append((q*Ns).sum())
    Mv=(np.abs(a)**2*w).sum()
    mc=4*c/s**2;return (out[1]/out[0]-1)/T,math.sqrt(39.6353*m*max(0,1-m/mc)),math.sqrt(39.6353*m),Mv/N0
print("contents/cell  hop | growth measured | network formula | Einstein")
for s in (2,10):
    for m in (0.,.0005,.002,.01,.05,.2,.3):
        if m*s*s/(4*c)>=.95: continue
        N0=6000 if s==2 else 20000;th=max(math.sqrt(39.6*m),.05);g=run(m,N0,s,.03/th)
        print("%.4f  %3d | %.4f | %.4f | %.4f | mean contents %.4f"%(m,s,*g))
