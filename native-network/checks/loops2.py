# Marks (a)-(e) for loops.py
import numpy as np
from loops import *
rng=np.random.default_rng(2)
def G(h,q,g):
    gi=np.linalg.inv(g);qu=gi@q;q2=q@qu;tr=np.sum(gi*h);v=h@qu;R=.5*(np.outer(q,v)+np.outer(v,q)-q2*h-tr*np.outer(q,q));return R-.5*g*np.sum(gi*R)
UP=lambda h,gi:gi@h@gi
if __name__=="__main__":
  for name,imag in (('real time',False),('imaginary time',True)):
      E,g=metric(1/3,imag);gi=np.linalg.inv(g);T={k:-v for k,v in table(g).items()}
      print('\n==',name,' pieces in the table',len(T),' lengths^2 single, double, triple, all four:',[round(float(bit(m)@g@bit(m)),4) for m in (1,3,7,15)])
      a2={}
      for S,Tt,*_ in HINGES:a2.setdefault((bin(S).count('1'),bin(Tt).count('1')),set()).add(round(area2(S,Tt,g)/4,4))
      print('area^2 of hinges by group sizes',a2)
      herm=zero=0;rk=set();rk5=set()
      for _ in range(200):
          Z=np.exp(1j*rng.uniform(-np.pi,np.pi,4));k=K(T,Z);herm=max(herm,abs(k-k.conj().T).max()/abs(k).max());zero=max(zero,abs(k@relabel(g,Z)).max()/abs(k).max());s=np.linalg.svd(k)[1];rk.add(int((s>1e-9*s[0]).sum()))
          x=k[np.ix_([ix[m] for m in (7,11,13,14,15)],[ix[m] for m in (7,11,13,14,15)])];rk5.add(round(np.linalg.cond(x),1) if len(rk5)<4 else 0)
      print('(a) not symmetric by %.0e  (b) cost of relabeling %.0e  rank'%(herm,zero),rk,' triple+tick block conditioning',sorted(rk5)[-4:])
      ten=[m for m in SUB if bin(m).count('1')<=2];five=[m for m in SUB if m not in ten];I=[ix[m] for m in ten];J=[ix[m] for m in five]
      P,iu=smooth()                      # lengths from ten metric numbers at the start point
      A10=P[I]                           # singles and doubles <-> ten metric numbers
      for eps in (.4,.2,.1,.05,.025):
          q=eps*np.array([.7,-.4,1.1,.5]);Z=np.exp(1j*q);k=K(T,Z);ke=k[np.ix_(I,I)]-k[np.ix_(I,J)]@np.linalg.solve(k[np.ix_(J,J)],k[np.ix_(J,I)]);km=A10.T@ke@A10
          M=np.zeros((10,10))
          for i in range(10):
              for j in range(10):
                  hi,hj=[np.zeros((4,4)) for _ in 'ab'];hi[iu[i]]=hi[iu[i][::-1]]=1;hj[iu[j]]=hj[iu[j][::-1]]=1;M[i,j]=.5*np.sqrt(abs(np.linalg.det(g)))*np.sum(UP(hi,gi)*G(hj,q,g))
          x=np.vdot(M,km)/np.vdot(M,M);print('(d) wave size %.3f: loop weight / Einstein = %.6f%+.6fi, misfit %.4f'%(eps,x.real,x.imag,abs(km-M).max()/abs(M).max()))
