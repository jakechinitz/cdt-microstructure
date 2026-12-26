from cost2 import *
from scipy.interpolate import BSpline
T=np.arange(-6,20)+.5;unit=3*abs(np.linalg.det(E));mem={}
def dens(k):
    if k not in mem: mem[k]=np.nan_to_num(BSpline.basis_element(np.array(k,float),extrapolate=False)(T))*4/(k[-1]-k[0])
    return mem[k]
def volume(w,P):
    P=np.array(P);t=w.tick[P];D=np.array([[[0. if i==j else w.sp(p[i],p[j]) for j in range(5)] for i in range(5)] for p in P.tolist()])+(t[:,:,None]-t[:,None,:])**2/9
    G=(D[:,0,1:,None]+D[:,0,None,1:]-D[:,1:,1:])/2;dt=(t[:,1:]-t[:,:1]).astype(float);q=np.einsum('bi,bij,bj->b',dt,np.linalg.pinv(G),dt)
    c=np.array([v if v[0]!='y' else (.5,)+tuple(v[2:]) for v in w.id],float);X=np.c_[c@n3,w.tick];det=lambda A:np.linalg.det(A[P[:,1:]]-A[P[:,:1]]);d=(np.sqrt(np.linalg.det(G)*q)-np.sign(det(w.X))*det(X))/(24*unit);V=np.zeros(len(T))
    for i in np.nonzero(abs(d)>1e-10)[0]: V+=d[i]*dens(tuple(sorted(t[i])))
    return V
def go(nm,cells,R=3.3):
    w=Web('plain','mirror',1,cells=cells,R=R);P=w.pieces();a,b=w.isok(P);V=volume(w,P);S,f,_=bend2(w,P,cells,0);n=collections.Counter(sum(c) for c in cells);mi=max(len(w.pv[i]) for i in np.nonzero(w.rad<w.R-2)[0]);mo=max(map(len,w.nb))
    print('%s: %d cells | impossible %d %d | links in %d out %d | cost %.2f, bend to %.2f | %d pieces %.0fs'%(nm,len(cells),(~a).sum(),(~b).sum(),mi,mo,S,f,len(P),time.time()-t0));print('   cells a tick ',[n[s] for s in range(max(n)+1)]);print('   extra space at cuts 0.5, 1.5, ..:',np.round(V[(T>0)&(T<max(n)+5)],3).tolist(),flush=True);return V
if __name__=='__main__':
    go('single cell (GPT: most 0.289)',[(0,0,0)])
    L=13;go('THREAD',[((s+2)//3,(s+1)//3,s//3) for s in range(L)])
    rng=range(6);go('RIBBON',[c for c in itertools.product(rng,repeat=3) if max(c)-min(c)<=1 and sum(c)<L])
    go('OPENING',[c for c in itertools.product(range(6),repeat=3) if sum(c)<=5],R=3.0)
