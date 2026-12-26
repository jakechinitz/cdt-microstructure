import numpy as np, itertools as it
from loops import *
from loops3 import I,J
from channels import pack,Ks,inertia,DD,A11,b,simplex
rng=np.random.default_rng(9)
def direct(g,q):                      # H.13: each piece gives J_A^T J_theta, by brute-force derivatives; then assemble the wave
    k=np.zeros((len(q),15,15),complex)
    for p in it.permutations(range(4)):
        V=verts((0,0,0,0),p);X=np.array(V,float);l2=np.array([[(x-y)@g@(x-y) for y in X] for x in X]);ed=list(it.combinations(range(5),2));JA=[];JT=[];e=1e-5
        for i,j in ed:
            R=np.zeros((5,5));R[i,j]=R[j,i]=e;Ap,tp=simplex(l2+R);Am,tm=simplex(l2-R);JA.append((Ap-Am)/(2*e));JT.append((tp-tm)/(2*e))
        H=np.array(JA)@np.array(JT).T
        for a,(i,j) in enumerate(ed):
            m1,y1=edge(V[i],V[j])
            for c,(u,v) in enumerate(ed):
                m2,y2=edge(V[u],V[v]);k[:,ix[m1],ix[m2]]+=H[a,c]*np.exp(1j*q@(np.array(y2)-np.array(y1)))
    return -k
q=rng.uniform(-np.pi,np.pi,(300,4));E,g=metric(1/3,True)
for nm,gg in (('four-link web',g),('cubic grid',np.eye(4)),('cubic grid sheared a little',np.eye(4)+.05*np.array([[0,1,-.5,.3],[1,0,.4,-.2],[-.5,.4,0,.6],[.3,-.2,.6,0]]))):
    a=direct(gg,q);c=Ks(pack(gg),q);print('built two ways,',nm,': differ by %.0e'%(abs(a-c).max()/abs(c).max()),' costs',inertia(a,1e-7),' eliminated five',inertia(a[:,J][:,:,J],1e-7))
# five NONMETRIC directions = lengths that no metric can give (H.13 wording), instead of the five long diagonals
from loops2 import smooth
Pm,_=smooth();Q=np.linalg.svd(Pm)[0][:,10:]
x=1e-2*rng.normal(size=(200,4));print('cubic, five directions no metric can give, long waves',inertia(np.einsum('ai,nab,bj->nij',Q,Ks(pack(np.eye(4)),x),Q),1e-7),'; four-link',inertia(np.einsum('ai,nab,bj->nij',Q,Ks(pack(g),x),Q),1e-7))
# 2. proper test, on a closed flat patch: numbers fixed. first-order identity gives -sum A0 theta'' = + sum A' theta'
v=np.array(verts((0,0,0,0),(0,1,2,3)),float);l2=np.array([[(s-t)@g@(s-t) for t in v] for s in v]);R=rng.normal(size=(5,5));R=(R+R.T)*(1-np.eye(5));e=1e-3
A0,t0=simplex(l2);Ap,tp=simplex(l2+e*R);Am,tm=simplex(l2-e*R);print('2. one piece: numbers fixed %.5f , areas following %.5f (opposite)'%(-A0@(tp+tm-2*t0)/e**2,-((Ap-Am)@(tp-tm))/(4*e*e)))
# 3b again, only gravity: let the five long diagonals settle, compare ten-number costs
def schur(k):return k[:,I][:,:,I]-k[:,I][:,:,J]@np.linalg.solve(k[:,J][:,:,J],k[:,J][:,:,I])
print('3b. gravity alone: change of cost / t, at small t')
for eps in (.8,.4,.2,.1,.05):
    x=rng.normal(size=(200,4));x*=eps/np.linalg.norm(x,axis=1)[:,None];k=Ks(pack(g),x);D=DD(x)*A11;t=1e-4;s0=schur(k);s1=schur(k+t*D);w=0
    for a0,a1 in zip(s0,s1):
        ev,U=np.linalg.eigh(a0);keep=abs(ev)>1e-9;U=U[:,keep];ev=ev[keep];M=U.conj().T@(a1-a0)@U/np.sqrt(abs(np.outer(ev,ev)));w=max(w,np.linalg.norm(M,2)/t)
    print('    wave size %.2f : %.4f'%(eps,w))
# where does the 10/1 pattern first break?
q=rng.uniform(-np.pi,np.pi,(20000,4));k=Ks(pack(g),q);D=DD(q)*A11
for t in (.02,.025,.03,.045,.0625):
    w=np.linalg.eigvalsh(k+t*D);bad=(w>1e-9).sum(1)>1;print('    t %.4f broken at %.2f%% of waves, longest broken wave size %.2f'%(t,100*bad.mean(),np.linalg.norm(q[bad],axis=1).min() if bad.any() else np.nan))
# 4. jitter of the areas from the weight itself: ln W = (b/A_ch)*S, S = s*Ks/2 ; only the 10 suppressed directions, relabelings and the odd one left out (so an underestimate)
var={}
hs=[(S,Tt) for S,Tt,*_ in HINGES]
rows=[]
for S,Tt in hs:
    A2=area2(S,Tt,g);rows.append([(ix[m],np.array(y),f/(4*np.sqrt(A2))) for (m,y),f in darea2(S,Tt,g).items()])
ev,U=np.linalg.eigh(k);inv=np.where(ev<-1e-6,-1/np.where(ev<-1e-6,ev,-1),0)
for (S,Tt),row in zip(hs,rows):
    d=np.zeros((len(q),15),complex)
    for i,y,f in row:d[:,i]+=f*np.exp(1j*q@y)
    c=np.einsum('ni,nij->nj',d,U);var.setdefault((bin(S).count('1'),bin(Tt).count('1')),[]).append(np.mean(np.sum(abs(c)**2*inv,1)))
print('4. jitter of the channel number round a loop, from the weight itself, in units sqrt(N) (N = channels in the smallest triangle)')
s={}
for h,x in var.items():s[h]=np.sqrt(np.mean(x)/(b*A11));print('   ',h,'%.3f'%s[h],' spread between loops of the kind %.3f'%(np.std(np.sqrt(np.array(x)/(b*A11)))))
m=min(s.values());print('    least jitter %.2f sqrt(N). Staircase left in the response 2 exp(-2 pi^2 s^2): N=1 %.1e, N=2 %.1e, N=10 %.1e'%(m,*[2*np.exp(-2*np.pi**2*m*m*n) for n in (1,2,10)]),' relative jitter at N=1,10,100: %.2f %.2f %.2f'%tuple(m/np.sqrt(n) for n in (1,10,100)))
