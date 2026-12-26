import numpy as np
from rule import S,V,G,d,sg
s2=[]
for v in d:
    w,U=np.linalg.eigh(np.einsum('a,aij->ij',-v,sg));s2.append(U[:,1])
V2=np.array(s2).conj()/np.sqrt(2);G2=V2@V2.conj().T;S2=2*G2-np.eye(4)
def total(m):
    Z=np.zeros((4,4));St=np.block([[S,Z],[Z,S2]]);I=np.eye(4)
    C=np.block([[I-G+np.cos(m)*G,-1j*np.sin(m)*V@V2.conj().T],[-1j*np.sin(m)*V2@V.conj().T,I-G2+np.cos(m)*G2]]);return St@C
def wave(k,n,m):
    ph=k*d@n;U=np.diag(np.exp(-1j*np.tile(-ph,2)))if 0 else np.diag(np.exp(-1j*np.tile(ph,2)))
    M=U@total(m);w,E=np.linalg.eig(M);om=-np.angle(w)  # steps: phase e^{-i om}
    z=[i for i in range(8) if 1e-9<om[i]<1.2];i=min(z,key=lambda i:om[i]);a=E[:,i];a=a/np.linalg.norm(a);p=(abs(a)**2).reshape(2,4).sum(0);return om[i],p,ph,a
if __name__=='__main__':
    print('lossless',abs(total(.3)@total(.3).conj().T-np.eye(8)).max());rng=np.random.default_rng(1);N=rng.normal(size=(200,3));N/=np.linalg.norm(N,axis=1)[:,None]
    for m,ks in((0.,(.05,.1,.2,.3,.6)),(.05,(0.,.05,.1,.15,.3))):
        for k in ks:
            r=[];vv=[]
            for n in N:
                om,p,ph,_=wave(max(k,1e-6),n,m);q=om-ph;tick=q.mean();own=p@q;r.append((2*tick+own)/3/tick);vv.append(3*(p@d)@n)
            r=np.array(r);v=np.mean(vv);print('%s k %.2f: speed/light %.3f | count per energy %.4f +- %.4f over directions | law %.4f | own turns per energy would give %.3f'%('light' if m==0 else 'stock',k,v,r.mean(),r.std(),1-v*v/3,3*r.mean()-2))
