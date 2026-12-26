# Algebra only. Two checks on claims made in WHERE WE STAND.md.
import numpy as np
src=open('mix.py').read().split('A=[];y=[]')[0];exec(src)
# A. Which mixes ignore turning the frame, if only the 3 space turnings are allowed, only the 3 tilts, or all 6?
t=np.ones(4)/2                                   # the tick direction in link steps
def gens():
    out=[]
    for i in range(4):
        for j in range(i+1,4):
            K=np.zeros((4,4));K[i,j]=1;K[j,i]=-1;out.append(gi@K)
    return out
Ei=np.linalg.inv(E)                               # link parts: x^m = y^a E[a,m]
def rot(kind):
    o=[]
    for (i,j) in ([(1,2),(1,3),(2,3)] if kind=='space' else [(0,1),(0,2),(0,3)] if kind=='tilt' else [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]):
        K=np.zeros((4,4));K[i,j]=1;K[j,i]=-1;L=eta@K                # L^m_n, eta L antisymmetric
        o.append(Ei.T@L@E.T)                                          # to link basis
    return o
for kind in ('space','tilt','all'):
    R=rot(kind)
    for W in R: assert np.allclose(g@W+(g@W).T,0)
    M=[]
    for _ in range(300):
        q=rng.normal(size=4);W=sum(rng.normal()*w for w in R);B=rng.normal(size=(4,4));M.append(three(B+W,q)-three(B,q))
    s=np.linalg.svd(np.array(M));n=(s[1]<1e-9*s[1][0]).sum();print('turnings allowed:',kind,' mixes left:',n,np.round(s[2][-1]/s[2][-1][0]*.25,4))
# B. GPT's point: is the symmetric source conserved for a resting path (links 0,1,2,3 in turn)?
P=1.;p=np.ones(4)*P/4;Lin=np.eye(4)[0];Lout=np.eye(4)[1]
J=lambda L:np.outer(L,p);now,prev=J(Lout),J(Lin)
first=now.sum(0)-prev[0]                          # sum_a J^{ab}(x) - J^{ab}(x-e_a); only x-e_0 is occupied
second=now.sum(1)-prev[:,0]
print('directed current, leftover',first,' other index, leftover',second)
