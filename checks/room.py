import numpy as np
from rule import S,d
def pos(T,t):
    a=np.arange(T+1);x=np.stack(np.meshgrid(a,a,a,indexing='ij'),-1);x4=t-x.sum(-1);return x[...,0:1]*d[0]+x[...,1:2]*d[1]+x[...,2:3]*d[2]+x4[...,None]*d[3],x4>=0
def sh(f,i):
    if i==3:return f
    g=np.zeros_like(f);s=[slice(None)]*3;q=[slice(None)]*3;s[i]=slice(1,None);q[i]=slice(None,-1);g[tuple(s)]=f[tuple(q)];return g
# (a) light's rule from one event, and from a patch
def light(T,w):
    N=T+1+(0 if w==0 else 16);off=0 if w==0 else 8;a=np.arange(N)-off;x=np.stack(np.meshgrid(a,a,a,indexing='ij'),-1)
    def P(t):return x[...,0:1]*d[0]+x[...,1:2]*d[1]+x[...,2:3]*d[2]+(t-x.sum(-1))[...,None]*d[3]
    r0=(P(0)**2).sum(-1);env=(r0<1e-9).astype(float) if w==0 else np.exp(-r0/(4*w*w));v=np.linalg.svd((S+np.eye(4))/2)[0][:,0];A=[env*v[j] for j in range(4)];n=sum((abs(q)**2).sum() for q in A)
    for t in range(T):A=[sh(sum(S[j,k]*A[k] for k in range(4)),j) for j in range(4)]
    p=sum(abs(q)**2 for q in A)/n;r=np.sqrt((P(T)**2).sum(-1));return p[r>T/3+2+2*w].sum(),p.sum(),r[p>1e-3*p.max()].max()
def main():
  for w in(0,1.5,3):
      for T in(24,48):o,tot,far=light(T,w);print('(a) light rule, patch %.1f, tick %d: outside light\'s reach %.3f, total %.4f, farthest %.0f (light %.0f)'%(w,T,o,tot,far,T/3))
  # (b) room rule
  T=90;f0=np.zeros((T+1,)*3);f1=f0.copy();tot=[0,0];pt=[0,0,0,0];q=3.
  for t in range(T):
      s1=[sh(f1,i) for i in range(4)];g0=[sh(f0,i) for i in range(4)] # f0 two steps back
      two=sum(sh(g0[i],j) for i in range(4) for j in range(i));new=.5*sum(s1)-two/6
      i=t%4;pt[i]+=1;new[pt[0],pt[1],pt[2]]+=q;f0,f1=f1,new;tot.append(f1.sum())
  tot=np.array(tot);dd=tot[2:]-2*tot[1:-1]+tot[:-2];print('(b) V\'\' every tick: %.8f to %.8f'%(dd.min(),dd.max()))
  X,ok=pos(T,T);c=X[pt[0],pt[1],pt[2]];r=np.sqrt(((X-c)**2).sum(-1));m=ok;out=(r>T/3+2)&m;print('    outside light\'s reach: %.4f of the room; largest room there %.1e of the value at 5 steps'%(abs(f1[out]).sum()/abs(f1[m]).sum(),abs(f1[out]).max()/f1[m&(abs(r-5)<.6)].mean()))
  v=(X-c)/np.maximum(r,1e-9)[...,None]
  # average two neighbouring ticks' cells: settle over the four-tick cycle by radial bins
  for lo,hi in((3,5),(6,9),(9,12),(12,15),(15,18),(18,21),(21,24),(24,27)):
      z=m&(r>=lo)&(r<hi);val=f1[z]*r[z];D=[('links',max(0,0)),];dirs={'link':d,'anti-link':-d,'axis':np.vstack([np.eye(3),-np.eye(3)])};o=[]
      for nme,U in dirs.items():
          k=(v[z]@U.T).max(1)>np.cos(np.radians(18));o.append('%s %.2f'%(nme,val[k].mean()))
      print('    %2d-%2d steps: room x distance %.3f (law %.3f) | by direction %s'%(lo,hi,val.mean(),9*q*8/3/np.sqrt(3)*2/4/np.pi,', '.join(o)))
  
if __name__=="__main__":main()
