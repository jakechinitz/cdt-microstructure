# Algebra only (weak field, one wave at a time).
import numpy as np
c=1/3.;r=1/np.sqrt(3);d=np.array([[r,r,r],[r,-r,-r],[-r,r,-r],[-r,-r,r]]);E=np.c_[c*np.ones(4),d];eta=np.diag([-1.,1,1,1]);g=E@eta@E.T;gi=np.linalg.inv(g);rng=np.random.default_rng(0)
def G(h,q):            # linear Einstein tensor of h_ab exp(i q.x), q lower index in link steps
    qu=gi@q;q2=q@qu;tr=np.sum(gi*h);v=h@qu;R=.5*(np.outer(q,v)+np.outer(v,q)-q2*h-tr*np.outer(q,q));return R-.5*g*np.sum(gi*R)
def riem(h,q):return np.array([[[[q[b]*q[m]*h[a,n]+q[a]*q[n]*h[b,m]-q[a]*q[m]*h[b,n]-q[b]*q[n]*h[a,m] for n in range(4)] for m in range(4)] for b in range(4)] for a in range(4)])
own=[np.array([[g[a,b]*((a==s)+(b==s)) for b in range(4)] for a in range(4)]) for s in range(4)]          # new sheets: family s, shift s
def slip(a,b):                                                                                              # sheet of family b, shift a : theta^a gets dx^b
    B=np.zeros((4,4));B[a,b]=1;h=g@B;return h+h.T
allb=[slip(a,b) for a in range(4) for b in range(4)];assert all(np.allclose(own[s],slip(s,s)) for s in range(4))
def lower(w,k):return E@eta@np.r_[w/1.,k] # wave covector in link steps (x0 = c t units)
def count(basis,q):   # source-free waves that are not relabelings
    M=np.array([G(h,q).ravel() for h in basis]).T;u,s,vt=np.linalg.svd(M);n=(s<1e-9*s[0]).sum()+(len(basis)-len(s) if len(basis)>len(s) else 0);K=vt[len(basis)-n:]
    if n==0:return 0,s[-1]/s[0]
    Rm=np.array([riem(sum(k*h for k,h in zip(v,basis)),q).ravel() for v in K]).T;return np.linalg.matrix_rank(Rm,1e-8),s[-1]/s[0]
a=[];b=[];mn=[]
for _ in range(2000):
    k=rng.normal(size=3);k/=np.linalg.norm(k);q=lower(np.linalg.norm(k),k);x,m=count(own,q);a.append(x);mn.append(m)
    if _<200:b.append(count(allb,q)[0])
print('gravity waves carried. four families of new sheets: %s (2000 directions, closest miss %.1e). with slip sheets: %s'%(sorted(set(a)),min(mn),sorted(set(b))))
for nm,k in(('along a link',d[0]),('along an axis',np.array([0,0,1.])),('along a sheet edge',(d[0]-d[1])/np.linalg.norm(d[0]-d[1]))):
    print('   special direction',nm,[count(own,lower(s,k*1.))[0] for s in(1,-1)])
res=[];res2=[];T=np.outer(E@eta@np.r_[1,0,0,0],E@eta@np.r_[1,0,0,0])
for _ in range(500):
    k=rng.normal(size=3);k/=np.linalg.norm(k);q=lower(0,k)
    for basis,o in((own,res),(allb,res2)):
        M=np.array([G(h,q).ravel() for h in basis]).T;z=np.linalg.lstsq(M,T.ravel(),rcond=None)[0];o.append(np.linalg.norm(M@z-T.ravel())/np.linalg.norm(T))
print('pull of stock at rest. part that cannot be made: new sheets only %.2f to %.2f, with slip sheets %.0e'%(min(res),max(res),max(res2)))
# explicit answer for stock
B=np.eye(4)-.5*np.ones((4,4));k=rng.normal(size=3);q=lower(0,k);h=g@B;h=h+h.T;X=G(h,q);print('pattern (own +1/2, slip -1/2): G / T constant',np.ptp((X/T)/ (k@k)).round(12),', h time, space parts',np.round(np.linalg.solve(E@eta,np.linalg.solve(E@eta,h).T),6).tolist())
print('expansion, same new sheets in all four families: conformal',np.allclose(sum(own),2*g))
S=.5*np.ones((4,4))-np.eye(4);print('that pattern is minus the lossless four-port matrix',np.allclose(B,-S),', S S^T = 1',np.allclose(S@S.T,np.eye(4)))
def newcells(a,b):  # change of volume of a slice at rest and of 4-volume
    M=np.zeros((4,4));M[a,b]=1;return np.trace(M)
print('new cells (4-volume) per sheet: own',newcells(0,0),' slip',newcells(0,1))
