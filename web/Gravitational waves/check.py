import numpy as np, itertools
from modes import *
# --- algebra checks
rng=np.random.default_rng(0);eta=np.diag([1,1,1,-1.])
K=rng.normal(size=4);xi=rng.normal(size=4);print('renaming of places costs nothing: %.1e'%abs(ein(np.outer(K,xi)+np.outer(xi,K),K,eta)[0]).max())
k=rng.normal(size=3);k/=np.linalg.norm(k);a=np.cross(k,[1,0,0]);a/=np.linalg.norm(a);b=np.cross(k,a);h=np.zeros((4,4));h[:3,:3]=np.outer(a,a)-np.outer(b,b);print('true gravitational wave at light speed solves it: %.1e'%abs(ein(h,np.r_[k,-1],eta)[0]).max(),'| at speed 0.9: %.2f'%abs(ein(h,np.r_[k,-.9],eta)[0]).max())
# --- which moves are enough
def Hs(real):
    et=np.diag([1,1,1,-1. if real else 1.]);th=np.linalg.inv(E).T;low=E@et
    return {(f,g):np.outer(th[f],low[g])+np.outer(low[g],th[f]) for f in range(4) for g in range(4)},et
H,et=Hs(True);P=[(f,g) for f in range(4) for g in range(4)]
sets={'births only (4)':[[(f,f)] for f in range(4)],'slides only (12)':[[p] for p in P if p[0]!=p[1]],'even slides only (6)':[[(f,g),(g,f)] for f in range(4) for g in range(f)],'births + even slides (10)':[[(f,f)] for f in range(4)]+[[(f,g),(g,f)] for f in range(4) for g in range(f)],'all (16)':[[p] for p in P]}
iu=np.triu_indices(4)
print('shapes reached out of 10 (moves + renaming), lowest and highest over 300 waves, also at light speed; without renaming')
for nm,S in sets.items():
    r=[];q=[];mn=9
    for t in range(300):
        k=rng.normal(size=3);k/=np.linalg.norm(k);w=1. if t%2 else rng.uniform(-2,2);K=np.r_[k,-w]
        A=[sum(H[p] for p in s)[iu] for s in S];G=[(np.outer(K,e)+np.outer(e,K))[iu] for e in np.eye(4)]
        s=np.linalg.svd(np.array(A+G),compute_uv=False);r.append((s>1e-9).sum());q.append(np.linalg.matrix_rank(np.array(A)));mn=min(mn,s[min(9,len(s)-1)])
    print('  %-26s %d to %d | %d | weakest %.3f'%(nm,min(r),max(r),max(q),mn))
# --- the web itself, any move pattern as a plane wave; imaginary time
from numpy.linalg import inv
PRr=[(i,j) for i in range(5) for j in range(i+1,5)]
def web(s,th,M=16):  # s[f,g] complex amplitude, th[f] phase step along link f ; mean cost per event
    ph0=2*np.pi*np.arange(M)/M;tot=0
    def stepv(f,ph): return E[f]+np.einsum('g,m,gd->md',np.ones(4),np.zeros(M),E)*0+np.real(np.exp(1j*ph)[:,None]*(s[f]@E)[None])
    memo={}
    def L2(sub,off):   # squared mean step over all chains of the set, base at phase ph0+off
        key=(sub,round(off,12))
        if key not in memo:
            fs=[f for f in range(4) if sub>>f&1];X=0;c=0
            for o in itertools.permutations(fs):
                p=off
                for f in o: X=X+stepv(f,ph0+p);p+=th[f]
                c+=1
            X=X/c;memo[key]=(X**2).sum(1)
        return memo[key]
    dl={}
    for o in itertools.permutations(range(4)):
        mask=[0];
        for f in o: mask.append(mask[-1]|1<<f)
        T=lambda m:sum(th[f] for f in range(4) if m>>f&1)
        for i,j in PRr:
            r=[x for x in range(5) if x not in (i,j)];base=-T(mask[r[0]])   # hinge starts at phase ph0
            l=np.zeros((M,5,5))
            for a in range(5):
                for b in range(a+1,5): l[:,a,b]=l[:,b,a]=L2(mask[b]^mask[a],base+T(mask[a]))
            G=(l[:,0,1:,None]+l[:,0,None,1:]-l[:,1:,1:])/2;Q=inv(G);B=np.r_[-np.ones((1,4)),np.eye(4)];U=B@Q@B.T
            an=np.arccos(-U[:,i,j]/np.sqrt(U[:,i,i]*U[:,j,j]));A,Bb=mask[r[1]]^mask[r[0]],mask[r[2]]^mask[r[1]];k=(A,Bb)
            if k not in dl: p,q,d=l[:,r[0],r[1]],l[:,r[1],r[2]],l[:,r[0],r[2]];dl[k]=[np.sqrt(2*(p*q+q*d+d*p)-p*p-q*q-d*d)/4,2*np.pi]
            dl[k][1]=dl[k][1]-an
    return sum((a*d).mean() for a,d in dl.values())
V=abs(np.linalg.det(E));HE,ee=Hs(False);print('volume per event %.4f'%V)
def known(s,K):
    h=sum(s[p]*HE[p] for p in P);G,_=ein(h.astype(complex),K.astype(complex),ee);return -.25*V*.5*np.real(np.sum(np.conj(h)*G))
import time;t0=time.time()
print('web against Einstein (imaginary time), random waves:  wave length in links | births | slides | both')
for lam in (100,40,20,10,6):
    row=[]
    for kind in (0,1,2):
        e=[]
        for t in range(6):
            r2=np.random.default_rng(100*kind+t);u=r2.normal(size=4);K=2*np.pi/lam*u/np.linalg.norm(u);s=r2.normal(size=(4,4))+0j;s*=np.eye(4) if kind==0 else (1-np.eye(4)) if kind==1 else 1
            ep=2e-3;S=(web(ep*s,E@K)+web(-ep*s,E@K))/2/ep**2;e.append(S/known(s,K)-1)
        row.append('%+.4f to %+.4f'%(min(e),max(e)))
    print('  %4d | '%lam+' | '.join(row),' %.0fs'%(time.time()-t0),flush=True)
