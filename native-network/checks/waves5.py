import numpy as np
from loops import *
from waves4 import poly,ks
rng=np.random.default_rng(5)
print('\ngrowth per tick, 60 random directions each')
for size in (.05,.1,.2,.4,.8,1.2,1.6,2.,2.5,3.):
    L=[];X=[];nl=[]
    for _ in range(60):
        k=rng.normal(size=3);k*=size/np.linalg.norm(k);n,c=poly(np.exp(1j*ks@k));f=np.zeros(n[-1]-n[0]+1,complex);f[n-n[0]]=c;r=np.roots(f[::-1]);o=np.argsort(abs(np.angle(r)));L.append(abs(abs(r[o[:4]])-1).max());X.append(abs(abs(r[o[4:]])-1).max());nl.append((np.abs(np.angle(r))[o[3]],np.abs(np.angle(r))[o[4]]))
    nl=np.array(nl);print('  k %.2f  light waves %.1e  fast flickers %.3f   turn per tick: light up to %.3f, flickers from %.3f'%(size,max(L),max(X),nl[:,0].max(),nl[:,1].min()))
n,c=poly(np.exp(1j*ks@np.array([1e-3,.5e-3,-.7e-3])));f=np.zeros(n[-1]-n[0]+1,complex);f[n-n[0]]=c;r=np.roots(f[::-1]);print('uniform space, periods of the flickers in ticks',sorted({round(2*np.pi/abs(a),2) for a in np.angle(r) if abs(a)>.02}))
print('imaginary time: signs of the 11 costs (plus, minus) over 20,000 random waves')
E,g=metric(1/3,True);T={k:-v for k,v in table(g).items()};off=np.array(list(T));M=np.array(list(T.values()));cnt={};low=9
for _ in range(20):
    q=rng.uniform(-np.pi,np.pi,(1000,4));k=np.einsum('nk,kij->nij',np.exp(1j*q@off.T),M);w=np.linalg.eigvalsh(k);a=np.sort(abs(w),1);s=(w>1e-9).sum(1),(w<-1e-9).sum(1)
    for x in zip(*s):cnt[tuple(int(y) for y in x)]=cnt.get(tuple(int(y) for y in x),0)+1
    low=min(low,(a[:,4]/a[:,-1]).min())
print('  ',cnt,' smallest nonzero cost / largest %.4f'%low)
w=np.linalg.eigvalsh(np.einsum('k,kij->ij',np.exp(1j*off@(1e-2*np.array([.7,-.4,1.1,.5]))),M));print('   very long wave, the 11 costs',np.round(w[abs(w)>1e-9],6))
# is it the light speed? same count with other speeds of light in the web
