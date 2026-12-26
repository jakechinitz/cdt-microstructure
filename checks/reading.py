# How to read a diagonal from the sheets. h_ab(x) = change of (link a . link b) at the event x where both start.
# diagonal over links a,b from x:  h_aa at x+b  +  h_bb at x+a  +  2 h_ab at x      (the two FAR sides, and the angle at the near corner)
import numpy as np, itertools as it
from loops import *
from loops2 import G,UP
from loops3 import I,J,iu
rng=np.random.default_rng(6)
def read(g,B,Z):                      # all 15 lengths
    h=g@B;h=h+h.T;D=Z-1;s=np.zeros(15,complex)
    for m in SUB:
        S=[a for a in range(4) if m>>a&1]
        for n in range(1,len(S)+1):
            for U in it.combinations(S,n):
                for a in U:s[ix[m]]+=h[a,a]*np.prod([D[b] for b in U if b!=a])          # a inside U
        for n in range(2,len(S)+1):                                                    # a outside: groups of n links, n-1 differences
            for U in it.combinations(S,n):
                s[ix[m]]+=2/(n-1)*sum(h[a,b]*np.prod([D[c] for c in U if c not in(a,b)]) for a,b in it.combinations(U,2))
    return s
for im in (False,True):
    E,g=metric(1/3,im);gi=np.linalg.inv(g);T={k:-v for k,v in table(g).items()};t=r=0
    for _ in range(300):
        Z=np.exp(1j*rng.uniform(-np.pi,np.pi,4));X=rng.normal(size=(4,4));k=K(T,Z);t=max(t,abs(read(g,gi@(X-X.T),Z)).max());xi=rng.normal(size=4)
        a=read(g,np.outer(xi,Z-1),Z);b=relabel(g,Z)@xi;r=max(r,abs(a-b).max(),abs(k@a).max()/abs(k).max())
    print('imaginary' if im else 'real     ','any wavelength: turning changes lengths by %.0e ; relabeling: lengths wrong by, and cost, %.0e'%(t,r))
    for relax in (True,False):
        out=[]
        for eps in (.4,.2,.1,.05):
            w=0
            for _ in range(20):
                q=rng.normal(size=4);q*=eps/np.linalg.norm(q);Z=np.exp(1j*q);k=K(T,Z);A=[];Bs=[]
                for i in range(6):
                    B=rng.normal(size=(4,4));s=read(g,B,Z)
                    if relax:s[J]=-np.linalg.solve(k[np.ix_(J,J)],k[np.ix_(J,I)]@s[I])
                    A.append(s);Bs.append(B)
                A=np.array(A);c=(A.conj()@k@A.T).real*(1 if im else -1);H=[g@B+(g@B).T for B in Bs];M=.5*np.sqrt(abs(np.linalg.det(g)))*np.array([[np.sum(UP(a,gi)*G(b,q,g)) for b in H] for a in H]);w=max(w,abs(c-M).max()/abs(M).max())
            out.append(round(w,5))
        print('    against Einstein (=1/4,1/2,-1), wave size .4 .2 .1 .05, long diagonals','set by the weight itself' if relax else 'read off too          ',out)
E,g=metric(1/3);T={k:-v for k,v in table(g).items()};Z=np.array([-1,-1j,1,1]);Bc=np.zeros((4,4),complex);Bc[3,1]=1;Bc[1,3]=-1;Bc[3,2]=1j;Bc[2,3]=-1j
h=E@Bc@E.T;B=np.linalg.inv(g)@h;s=read(g,B,Z);print("GPT's pure turning, phases (-1,-i,1,1): metric change %.0e, loop cost %.0e"%(abs(h+h.T).max(),abs(np.vdot(s,K(T,Z)@s))))
