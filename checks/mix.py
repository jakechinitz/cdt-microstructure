# Algebra only. Weak field theta^a = dx^a + B^a_b dx^b, one wave q at a time, in link steps.
import numpy as np
c=1/3.;r=1/np.sqrt(3);d=np.array([[r,r,r],[r,-r,-r],[-r,r,-r],[-r,-r,r]]);E=np.c_[c*np.ones(4),d];eta=np.diag([-1.,1,1,1]);g=E@eta@E.T;gi=np.linalg.inv(g);rng=np.random.default_rng(0)
def G(h,q):
    qu=gi@q;q2=q@qu;tr=np.sum(gi*h);v=h@qu;R=.5*(np.outer(q,v)+np.outer(v,q)-q2*h-tr*np.outer(q,q));return R-.5*g*np.sum(gi*R)
def three(B,q): # shifts T^a_bc = q_b B^a_c - q_c B^a_b ; the three squares
    T=np.einsum('b,ac->abc',q,B);T=T-T.transpose(0,2,1);L=np.einsum('ax,xbc->abc',g,T);U=np.einsum('abc,ax,by,cz->xyz',L,gi,gi,gi)
    V=np.einsum('aab->b',T);return np.array([np.sum(L*U),np.einsum('abc,bac->',L,U),V@gi@V])
A=[];y=[]
for _ in range(400):
    B=rng.normal(size=(4,4));q=rng.normal(size=4);h=g@B;h=h+h.T
    A.append(three(B,q));y.append(-.5*np.sum((gi@h@gi)*G(h,q)))      # second-order part of sqrt(g) R/2, up to a boundary term
A=np.array(A);y=np.array(y);x,res,rk,_=np.linalg.lstsq(A,y,rcond=None);print('weight of angles = mix of the three squares:',np.round(x/abs(x[0])*.25,6),' misfit %.0e'%(np.abs(A@x-y).max()/np.abs(y).max()),' independent squares',rk)
# which mixes do not care about turning the four links (6 turnings, different from place to place)?
M=[]
for _ in range(400):
    q=rng.normal(size=4);W=rng.normal(size=(4,4));W=gi@(W-W.T);B=rng.normal(size=(4,4));M.append(three(B+W,q)-three(B,q))
s=np.linalg.svd(np.array(M));print('mixes blind to turning the links: %d, namely'%(s[1]<1e-9*s[1][0]).sum(),np.round(s[2][-1]/s[2][-1][0]*.25,6))
# number of free wave kinds for some mixes
def kinds(m):
    out=set()
    for _ in range(60):
        k=rng.normal(size=3);k/=np.linalg.norm(k);q=E@eta@np.r_[1,k];bas=np.eye(16).reshape(16,4,4);Q=np.zeros((16,16));f=lambda B:three(B,q)@m
        D=np.array([f(b) for b in bas])
        for i in range(16):
            for j in range(i,16):Q[i,j]=Q[j,i]=(f(bas[i]+bas[j])-D[i]-D[j])/2 if i!=j else D[i]
        w=np.linalg.svd(Q);ker=(w[1]<1e-9*w[1][0]).sum();q2=E@eta@np.r_[1.3,k];f2=lambda B:three(B,q2)@m;D=np.array([f2(b) for b in bas]);P=np.array([[ (f2(bas[i]+bas[j])-D[i]-D[j])/2 if i!=j else D[i] for j in range(16)] for i in range(16)]);out.add(int(ker-(np.linalg.svd(P)[1]<1e-9).sum()))
    return out
for nm,m in(('the paper\'s (1/4, 1/2, -1)',(.25,.5,-1)),('counting broken squares only (1, 0, 0)',(1,0,0)),('(1/4, 1/2, 0)',(.25,.5,0))):print('extra null conditions on the light cone, relative to off it:',nm,kinds(np.array(m,float)))
# stock: does the weight itself force half the trace? solve for the field of a conserved source and read time and space parts
k=np.array([.3,-.2,.5]);q=E@eta@np.r_[0,k];S=np.outer(E@eta@np.r_[1,0,0,0],E@eta@np.r_[1,0,0,0]);iu=[(a,b) for a in range(4) for b in range(a,4)]
def sym(a,b):
    h=np.zeros((4,4));h[a,b]=h[b,a]=1;return h
C=np.array([G(sym(*i),q).ravel() for i in iu]).T;gau=[];qu=gi@q
# harmonic gauge rows
rows=[];
for s_ in range(4):rows.append([ (sym(*i)@qu)[s_]-.5*q[s_]*np.sum(gi*sym(*i)) for i in iu])
z=np.linalg.lstsq(np.vstack([C,rows]),np.r_[S.ravel(),np.zeros(4)],rcond=None)[0];h=sum(v*sym(*i) for v,i in zip(z,iu));H=np.linalg.solve(E@eta,np.linalg.solve(E@eta,h).T);print('field of stock from the weight alone: time %.4f, space %.4f %.4f %.4f (equal means half the trace, no extra rule)'%tuple(np.diag(H)/H[0,0]))
