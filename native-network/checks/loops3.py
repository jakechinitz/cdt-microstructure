import numpy as np, itertools as it
from loops import *
from loops2 import G,UP
rng=np.random.default_rng(3);iu=[(a,b) for a in range(4) for b in range(a,4)]
P,_=smooth();ten=[m for m in SUB if bin(m).count('1')<=2];I=[ix[m] for m in ten];J=[ix[m] for m in SUB if m not in ten];tab={}
for im in (False,True):
    E,g=metric(1/3,im);tab[im]=(E,g,{k:-v for k,v in table(g).items()})
print('\n(d) lengths read at their middles')
for im in (False,True):
    E,g,T=tab[im];gi=np.linalg.inv(g)
    for eps in (.4,.2,.1,.05):
        w=0
        for _ in range(20):
            q=rng.normal(size=4);q*=eps/np.linalg.norm(q);Z=np.exp(1j*q);k=K(T,Z);ke=k[np.ix_(I,I)]-k[np.ix_(I,J)]@np.linalg.solve(k[np.ix_(J,J)],k[np.ix_(J,I)])
            A=P[I]*np.array([np.exp(.5j*q@bit(m)) for m in ten])[:,None];km=A.conj().T@ke@A;M=np.zeros((10,10))
            for i in range(10):
                for j in range(10):
                    hi,hj=np.zeros((4,4)),np.zeros((4,4));hi[iu[i]]=hi[iu[i][::-1]]=1;hj[iu[j]]=hj[iu[j][::-1]]=1;M[i,j]=.5*np.sqrt(abs(np.linalg.det(g)))*np.sum(UP(hi,gi)*G(hj,q,g))
            w=max(w,abs(km*(1 if im else -1)-M).max()/abs(M).max())
        print('   ','imaginary' if im else 'real     ','wave size %.2f  worst misfit %.5f'%(eps,w))
print('(c) turning and relabeling the four links, cost / cost of a random change of the same size')
def walk(g,B,Z):                      # diagonal = walk link by link, average over orders. B[:,b] = shift of link b (link steps)
    s=np.zeros(15,complex)
    for m in SUB:
        S=[a for a in range(4) if m>>a&1];o=list(it.permutations(S))
        for p in o:
            y=np.zeros(4)
            for a in p:s[ix[m]]+=2*(bit(m)@g@B[:,a])*np.prod(Z**y)/len(o);y[a]+=1
    return s
def corner(g,B,Z):                    # diagonal = angle between links that leave the SAME event
    return np.array([2*sum(bit(m)@g@B[:,a] for a in range(4) if m>>a&1) for m in SUB],complex)
E,g,T=tab[True];gi=np.linalg.inv(g)
for eps in (2.,1.,.5,.25,.125):
    out=[]
    for rule in (walk,corner):
        for kind in ('turn','relabel'):
            v=[]
            for _ in range(60):
                q=rng.normal(size=4);q*=eps/np.linalg.norm(q);Z=np.exp(1j*q);X=rng.normal(size=(4,4));k=K(T,Z);W=gi@(X-X.T) if kind=='turn' else np.outer(rng.normal(size=4),Z-1);s=rule(g,W,Z);R=rng.normal(size=(4,4));R*=np.linalg.norm(W)/np.linalg.norm(R);t=rule(g,R,Z);v.append(np.sqrt(abs(np.vdot(s,k@s))/abs(np.vdot(t,k@t))))
            out.append(np.median(v))
    print('    wave size %.3f  walk: turn %.1e relabel %.1e | same corner: turn %.1e relabel %.1e'%(eps,*out))
