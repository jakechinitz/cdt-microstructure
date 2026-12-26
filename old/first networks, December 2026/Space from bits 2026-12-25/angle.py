import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,sys,scipy.sparse as sp
from scipy.sparse.linalg import cg
from scipy.sparse.csgraph import connected_components
fn=sys.argv[1];b=open(fn,'rb').read();h=np.frombuffer(b[:64]);m,e,L=int(h[0]),int(h[1]),h[2];X=np.frombuffer(b[64:64+24*m]).reshape(m,3).copy();E=np.frombuffer(b[64+24*m:],np.int32).reshape(-1,2)
A=sp.coo_matrix((np.ones(2*e),(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(m,m)).tocsr();D=X[E[:,1]]-X[E[:,0]];D-=L*np.round(D/L);d=np.asarray(A.sum(1)).ravel();La=sp.diags(d)-A;x=X.copy()
for a in range(3):
    dv=np.bincount(E[:,0],D[:,a],m)-np.bincount(E[:,1],D[:,a],m);y,_=cg(La+1e-9*sp.identity(m),dv,rtol=1e-4,maxiter=1500);x[:,a]+=y
W=sp.diags(1/d)@A;n=h[5];M=48;ix=np.floor(x/L*M).astype(int)%M;ix=(ix[:,0]*M+ix[:,1])*M+ix[:,2]
fr=np.fft.fftfreq(M,1/M);Q=np.stack(np.meshgrid(fr,fr,fr,indexing='ij'),-1).reshape(-1,3);F=np.c_[Q,np.zeros(len(Q))];F-=F.mean(1)[:,None];K=np.sqrt((F**2).sum(1))
# natural density of cells must not count as scattering: use field per place = sum(d f)/sum(d)
den=np.bincount(ix,d,M**3)
for q in ((2,0,0),(3,0,0),(5,0,0)):
    v=np.array(q+(0,),float);v-=v.mean();kv=np.sqrt((v**2).sum());k=np.sqrt(.75)*kv*2*np.pi/n;co=(F@v)/np.maximum(K*kv,1e-9);sh=(K>.6*kv)&(K<1.4*kv);bad=sh&(co<np.cos(np.pi/6))
    f0=np.exp(2j*np.pi*(x@v[:3]+0)/L) if False else np.exp(2j*np.pi*(x@np.array(q))/L)
    f1=W@f0;w=np.arccos(np.clip((np.vdot(f0*d,f1)/np.vdot(f0*d,f0)).real,-1,1));g0,g1=f0,f1;T=int(6/w)+1;S=[]
    for t in range(1,T+1):
        if t%max(1,T//24)==0:
            g=np.bincount(ix,(d*g1).real,M**3)+1j*np.bincount(ix,(d*g1).imag,M**3);g=np.where(den>0,g/np.maximum(den,1),0);p=np.abs(np.fft.fftn(g.reshape(M,M,M)).ravel())**2;S.append((w*t,p[bad].sum(),p[sh].sum()))
        g0,g1=g1,2*(W@g1)-g0
    S=np.array(S);tot=S[0,2]/np.cos(S[0,0])**2 if abs(np.cos(S[0,0]))>.3 else S[:,2].max();z=S[:,0]<4
    # mean power sent elsewhere, per radian (time average of cos^2 is 1/2)
    r=np.polyfit(S[z,0],S[z,1]/S[:,2].max(),1);print('%s h %.4f k %.3f elsewhere: start %.4f, at 2,4,6 rad %.4f %.4f %.4f | rate per radian %.5f'%(fn,h[4],k,S[0,1]/S[:,2].max(),*[S[np.argmin(abs(S[:,0]-a)),1]/S[:,2].max() for a in(2,4,6)],r[0]),flush=True)
